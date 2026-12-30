"""Rebuild the released S08 panel from the public CEL files in Python."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import sqlite3
import tarfile

import numpy as np
import rdata

from calvin import read_cel
from design import ROOT, WORK, read, write, design
from fetch import fetch
from rma import sorted_profile, normalize_ranks, summarize

CHIPS = {
    "GPL23126": ("Clariom_D_Human", 2680, 2572),
    "GPL570": ("HG-U133_Plus_2", 1164, 1164),
}


def clariom(archive, names):
    member = "pd.clariom.d.human/inst/extdata/pd.clariom.d.human.sqlite"
    with tarfile.open(archive) as tar, closing(sqlite3.connect(":memory:")) as db:
        db.deserialize(tar.extractfile(member).read())
        db.execute("PRAGMA trusted_schema=OFF")
        db.execute("PRAGMA query_only=ON")
        ids = dict(db.execute("SELECT transcript_cluster_id, fsetid FROM core_mps"))
        assert len(ids) == len(set(ids.values())) == 138745
        query = "SELECT fid FROM core_mps CROSS JOIN pmfeature USING(fsetid)"
        pm = np.fromiter((r[0] for r in db.execute(query)), dtype=np.int32)
        groups = []
        for name in names:
            rows = db.execute("SELECT fid FROM pmfeature WHERE fsetid=?", (ids[name],))
            groups.append(np.array(sorted(x[0] for x in rows), dtype=np.int32))
    assert len(pm) == 1220891
    return pm, groups


def u133(archive, names):
    with tarfile.open(archive) as tar:
        with tar.extractfile("hgu133plus2cdf/data/hgu133plus2cdf.rda") as handle:
            data = rdata.read_rda(handle)
    sets = data["hgu133plus2cdf"]
    assert len(sets) == 54675
    blocks = {}
    for name, probes in sets.items():
        if list(probes.coords["dim_1"].values) != ["pm", "mm"]:
            raise ValueError(f"Unexpected layout for {name}")
        blocks[name] = probes.values[:, 0]
    pm = np.concatenate(list(blocks.values()))
    assert len(pm) == 604258
    return pm, [blocks[name] for name in names]


def layout(key, path):
    names = [x["feature_id"] for x in read(ROOT / "feature-map.tsv")
             if x["platform"] == key and x["included"] == "1"]
    assert len(names) == len(set(names)) == (6 if key == "GPL23126" else 11)
    pm, groups = (clariom if key == "GPL23126" else u133)(path, names)
    _, width, height = CHIPS[key]
    assert 1 <= pm.min() and pm.max() <= width * height
    assert all(len(group) > 0 for group in groups)
    chosen = np.concatenate(groups)
    assert np.isin(chosen, pm).all()
    return names, pm - 1, chosen - 1, np.cumsum(list(map(len, groups)))[:-1]


def check_design(rows, days, extension):
    def factors(keys):
        return np.eye(len(set(keys)))[np.unique(keys, return_inverse=True)[1]]

    donors = factors([r["donor"] for r in rows])
    contrasts = factors([r["arm"] + "/" + r["role"] for r in rows])
    covariates = [days]
    if rows[0]["platform"] == "GPL570":
        covariates.append([r["block"] for r in rows])
    for keys in covariates:
        nuisance = np.column_stack((donors, factors(keys)))
        rank = np.linalg.matrix_rank
        gain = rank(np.column_stack((nuisance, contrasts))) - rank(nuisance)
        if gain != (6 if extension else 2):
            raise ValueError("Visit and tissue contrasts are not identifiable")


def process(phase, series, rows, mapping, notify=None):
    names, pm, chosen, splits = mapping
    chip = CHIPS[rows[0]["platform"]]
    assert len(rows) == (220 if phase == "extension" else 42 if series == "GSE137218" else 108)

    def profile(row):
        day, intensity = read_cel(WORK / row["member"], *chip)
        return day, sorted_profile(intensity[pm].astype(float), intensity[chosen].astype(float))

    target = np.zeros(len(pm), dtype=float)
    days, ranks = [], []
    # Keep only the aggregate quantile curve and selected ranks in memory.
    with ThreadPoolExecutor(max_workers=3) as pool:
        for i in range(0, len(rows), 6):
            for day, (distribution, indexes) in pool.map(profile, rows[i:i+6]):
                days.append(day)
                ranks.append(indexes)
                target += distribution
                if notify:
                    notify(len(days), len(rows))
    check_design(rows, days, phase == "extension")
    values = normalize_ranks(target / len(rows), np.array(ranks).T)
    summaries = np.array([summarize(x) for x in np.split(values, splits)]).T
    assert summaries.shape == (len(rows), len(names)) and np.isfinite(summaries).all()
    output = [dict(gsm=row["gsm"], day=day, **dict(zip(names, scores, strict=True)))
              for row, day, scores in zip(rows, days, summaries, strict=True)]
    write(WORK / f"{phase}-{series}.tsv", output)


def normalize(roster, layouts, notify=None):
    processed = 0
    for platform, series in [("GPL23126", "GSE137218"), ("GPL570", "GSE201827")]:
        mapping = layout(platform, layouts[platform])
        for phase, all_rows in roster.items():
            rows = [row for row in all_rows if row["cohort"] == series]
            if rows:
                def report(n, total):
                    if notify:
                        notify(processed + n, f"{phase} {series} ({n}/{total})")
                    elif n % 25 == 0 or n == total:
                        print(phase, series, n, "/", total, flush=True)
                process(phase, series, rows, mapping, report)
                processed += len(rows)
    assert processed == 370


if __name__ == "__main__":
    normalize(design(), fetch())
