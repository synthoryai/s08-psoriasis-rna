"""Rebuild the locked six-gene probe map from public annotations, without expression data."""

import csv
import gzip
import json
import sqlite3
import tarfile
from contextlib import closing

from fetch import ROOT, WORK, retrieve

GENES = {
    "CD3D": "915",
    "CD3E": "916",
    "CXCL10": "3627",
    "MCM2": "4171",
    "MKI67": "4288",
    "TOP2A": "7153",
}
FIELDS = ["platform", "gene", "entrez", "feature_id", "included", "mapping_reason"]


def tables():
    src = json.loads((ROOT / "annotation.json").read_text())
    items = {}
    WORK.mkdir(exist_ok=True)
    for key, name in (
        ("GPL23126", "gpl23126.txt"),
        ("GPL570", "gpl570.gz"),
        ("database", "clariom.tar.gz"),
    ):
        row = src[key]
        out = WORK / name
        retrieve(
            (
                out,
                {
                    "url": row["source"],
                    "bytes": row["bytes"],
                    "sha256": row.get("full_platform_only_sha256", row.get("sha256")),
                },
            )
        )
        items[key] = out
    return items


def annotated_rows(handle):
    for line in handle:
        if line.startswith(b"ID\t"):
            break
    else:
        raise ValueError("No GEO header")
    for line in handle:
        if line.startswith(b"!"):
            break
        if line.strip():
            yield line.rstrip(b"\r\n")


def classify(platform, feature, names, ids):
    for gene, number in GENES.items():
        if gene not in names and number not in ids:
            continue
        keep = names == {gene} and ids == {number}
        reason = "single concordant assignment" if keep else "ambiguous gene assignment"
        yield (platform, gene, number, feature, str(int(keep)), reason)


def reconstruct(paths):
    rows = []
    with gzip.open(paths["GPL570"], "rb") as handle:
        for line in annotated_rows(handle):
            feature, _, sym, number, _ = line.split(b"\t", 4)
            rows.extend(
                classify(
                    "GPL570",
                    feature.decode(),
                    set(sym.decode().split(" /// ")),
                    set(number.decode().split(" /// ")),
                )
            )
    with paths["GPL23126"].open("rb") as handle:
        for line in annotated_rows(handle):
            fields = line.split(b"\t", 8)
            names, ids = set(), set()
            for item in fields[7].split(b" /// "):
                parts = item.split(b" // ")
                if len(parts) < 5:
                    continue
                names.add(parts[1].strip().decode())
                ids.add(parts[-1].strip().decode())
            rows.extend(classify("GPL23126", fields[0].decode(), names, ids))
    return sorted(rows)


def crosscheck(archive, rows):
    filename = "clariomdhumantranscriptcluster.db/inst/extdata/clariomdhumantranscriptcluster.sqlite"
    with tarfile.open(archive) as package, closing(sqlite3.connect(":memory:")) as db:
        db.deserialize(package.extractfile(filename).read())
        db.execute("PRAGMA trusted_schema=OFF")
        db.execute("PRAGMA query_only=ON")
        ids = tuple(GENES.values())
        actual = set(
            db.execute(
                "SELECT probe_id,gene_id FROM probes WHERE gene_id IN (?,?,?,?,?,?) AND is_multiple=0",
                ids,
            )
        )
        expected = {
            (row[3], row[2]) for row in rows if row[0] == "GPL23126" and row[4] == "1"
        }
        if actual != expected:
            raise ValueError("Clariom database differs from GEO")
        for row in rows:
            if row[0] == "GPL23126" and row[4] == "0":
                hit = db.execute(
                    "SELECT gene_id FROM probes WHERE probe_id=?", (row[3],)
                ).fetchall()
                if hit != [(None,)]:
                    raise ValueError("Check excluded Clariom assignment")


def main():
    paths = tables()
    rows = reconstruct(paths)
    crosscheck(paths["database"], rows)
    with (WORK / "reconstructed-map.tsv").open(
        "w", newline="", encoding="utf8"
    ) as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(
            [FIELDS, *rows]
        )
    if (WORK / "reconstructed-map.tsv").read_bytes() != (
        ROOT / "feature-map.tsv"
    ).read_bytes():
        raise ValueError("Rebuilt feature map differs from release")
    print(
        "GEO annotations match all 17 inclusions and one exclusion. Clariom cross-check passed."
    )


if __name__ == "__main__":
    main()
