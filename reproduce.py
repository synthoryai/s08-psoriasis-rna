"""Run from the public inputs by default or verify the smaller intermediate-data release."""

import argparse, json, math, subprocess
from fetch import fetch, digest, ROOT, WORK
from analysis import calculate
from design import design


def run(quick):
    design()
    if quick:
        return calculate(ROOT / "probes")
    fetch()
    subprocess.run(["Rscript", "--vanilla", "normalize.R"], cwd=ROOT, check=True)
    return calculate(WORK)


def compare(actual, reference, path="results"):
    if isinstance(reference, dict):
        assert actual.keys() == reference.keys(), path
        for k, v in reference.items():
            compare(actual[k], v, path + "." + k)
    elif isinstance(reference, list):
        assert len(actual) == len(reference), path
        for i, (a, b) in enumerate(zip(actual, reference, strict=True)):
            compare(a, b, path + f"[{i}]")
    elif isinstance(reference, float):
        if not math.isclose(actual, reference, rel_tol=2e-7, abs_tol=1e-7):
            raise ValueError(f"{path} changed: {actual} versus {reference}")
    else:
        assert actual == reference, path


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Use the checked intermediate data included with the release.",
    )
    args = parser.parse_args()
    WORK.mkdir(exist_ok=True)
    for name, expected in json.loads((ROOT / "checksums.json").read_text()).items():
        if digest(ROOT / name) != expected:
            raise ValueError("Source changed: " + name)
    results = run(args.quick)
    compare(results, json.loads((ROOT / "docs/evidence.json").read_text()))
    print(
        "Verified all estimates and diagnostics. Recalculation saved in work/results.json."
    )


if __name__ == "__main__":
    main()
