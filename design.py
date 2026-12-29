"""Reconstruct both sample sets before normalization."""

from collections import Counter, defaultdict
import csv
from fetch import ROOT, WORK, INDEX


def read(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rows):
    with p.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def design():
    WORK.mkdir(exist_ok=True)
    mapping = {}
    people = defaultdict(dict)
    arms = {}
    for x in read(ROOT / "design.tsv"):
        d = x["donor"]
        assert x["gsm"] not in mapping and x["role"] not in people[d]
        assert arms.setdefault(d, (x["cohort"], x["arm"])) == (x["cohort"], x["arm"])
        mapping[x["gsm"]] = x
        if x["role"].startswith("W52"):
            continue
        people[d][x["role"]] = x["gsm"]
    assert len(mapping) == 459
    assert Counter(arms.values()) == {
        ("GSE137218", "Secukinumab"): 14,
        ("GSE201827", "Secukinumab"): 54,
        ("GSE201827", "Placebo"): 28,
    }
    orig = []
    ext = []
    for d, p in sorted(people.items()):
        series, arm = arms[d]
        if arm == "Secukinumab" and {"BL_LS", "BL_NL", "W12_LS"} <= p.keys():
            orig.extend(p[k] for k in ("BL_LS", "BL_NL", "W12_LS"))
        if series == "GSE201827" and set(p) == {"BL_LS", "BL_NL", "W12_LS", "W12_NL"}:
            ext.extend(p[k] for k in ("BL_LS", "BL_NL", "W12_LS", "W12_NL"))
    assert (len(orig), len(ext), len(set(orig) & set(ext))) == (150, 220, 99)
    assert len(INDEX) == 271 and set(orig + ext) == INDEX.keys()
    assert Counter(mapping[g]["arm"] for g in ext) == {
        "Secukinumab": 132,
        "Placebo": 88,
    }
    result = {}
    for subset, order in [("original", sorted(orig)), ("extension", ext)]:
        result[subset] = []
        for g in order:
            m = mapping[g].copy()
            file = INDEX[g]["url"].split("/")[-1]
            assert file.startswith(g + "_") and file.endswith(".CEL.gz")
            m.update(
                member=file,
                block=file.split("_", 1)[1].split(".")[0],
                platform="GPL23126" if m["cohort"] == "GSE137218" else "GPL570",
            )
            result[subset].append(m)
        write(WORK / (subset + ".tsv"), result[subset])
    return result


if __name__ == "__main__":
    design()
