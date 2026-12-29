"""Download pinned public data and verify before analysis."""

from concurrent.futures import ThreadPoolExecutor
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
        return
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
            return
        except (OSError, ValueError) as e:
            if i == 4:
                raise
            print("Retrying", target.name, str(e), flush=True)
            time.sleep(2 ** (i + 1))


def fetch():
    WORK.mkdir(exist_ok=True)
    tasks = [(WORK / row["url"].split("/")[-1], row) for row in INDEX.values()]
    with ThreadPoolExecutor(4) as pool:
        for i, _ in enumerate(pool.map(retrieve, tasks), 1):
            if i % 25 == 0 or i == len(tasks):
                print(i, "arrays verified", flush=True)


if __name__ == "__main__":
    fetch()
