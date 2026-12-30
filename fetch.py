"""Download pinned public data and verify before analysis."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.request import Request, urlopen
from hashlib import file_digest
import json, shutil, time

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
INDEX = json.loads((ROOT / "inputs.json").read_text())


def digest(p):
    with p.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def verify(p, row):
    if p.stat().st_size != row["bytes"] or digest(p) != row["sha256"]:
        raise ValueError(f"Unexpected data for {p.name}")


def retrieve(args):
    target, row = args
    if target.exists():
        verify(target, row)
        return True
    tmp = target.with_suffix(".part")
    for i in range(5):
        try:
            url = row.get("uri", row.get("url"))
            headers = {"Accept-Encoding": "identity"}
            span = row.get("byte_range")
            if span:
                headers["Range"] = "bytes=" + span
                url += "&slice=" + span
            with (
                urlopen(Request(url, headers=headers), timeout=200) as response,
                tmp.open("wb") as out,
            ):
                if span and response.status != 206:
                    raise ValueError("Missing range response")
                shutil.copyfileobj(response, out, 1024**2)
            verify(tmp, row)
            tmp.replace(target)
            return False
        except (OSError, ValueError) as e:
            if i == 4:
                raise
            print("Retrying", target.name, str(e), flush=True)
            time.sleep(2 ** (i + 1))


def fetch(progress=None):
    """Verify the CEL files and both layout archives before opening them."""
    WORK.mkdir(exist_ok=True)
    layouts = json.loads((ROOT / "layouts.json").read_text())
    files = [*INDEX.values(), *layouts.values()]
    tasks = [(WORK / row["url"].rsplit("/", 1)[1], row) for row in files]
    total = sum(row["bytes"] for row in files)
    amounts = {True: 0, False: 0}
    with ThreadPoolExecutor(4) as pool:
        futures = {pool.submit(retrieve, item): item[1]["bytes"] for item in tasks}
        for i, job in enumerate(as_completed(futures), 1):
            amounts[job.result()] += futures[job]
            size = sum(amounts.values())
            if progress:
                progress.update(size/total, f"{i}/{len(tasks)} files ({size/1e9:.2f} GB)")
            elif i % 25 == 0 or i == len(tasks):
                print(i, "files verified", flush=True)
    if progress:
        progress.advance(", ".join(
            f"{amounts[k]/1e9:.2f} GB {label}" for k, label in
            [(False, "downloaded"), (True, "cached")] if amounts[k]
        ))
    return {key: WORK / row["url"].rsplit("/", 1)[1] for key, row in layouts.items()}


if __name__ == "__main__":
    fetch()
