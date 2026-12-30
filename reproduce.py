"""Reproduce the S08 study from CEL files or the released normalized panel."""

import argparse
import json
import receipt
import sys

from design import design
from fetch import INDEX, ROOT, WORK, digest, fetch
from progress import Progress, terminal


def stages(quick):
    steps = [
        ("Preparing computing environment", "Computing environment prepared", 3),
        ("Checking release and sample identities", "Release and sample identities checked", 3),
    ]
    if not quick:
        steps.extend([
            ("Retrieving and verifying inputs", "Input checksums verified", 51),
            ("Normalizing measurements", "CEL arrays normalized", 35),
        ])
    return steps + [
        ("Statistical analysis", "Statistical analysis complete", 5),
        ("Verifying published results", "Published results verified", 2),
        ("Generating figures and report", "Figures and report generated", 1),
    ]


def run(quick, progress):
    from analysis import calculate
    if not quick:
        from normalize import normalize

    WORK.mkdir(exist_ok=True)
    progress.advance()
    for name, expected in json.loads((ROOT / "checksums.json").read_text()).items():
        if digest(ROOT / name) != expected:
            raise ValueError("Source changed: " + name)
    roster = design()
    progress.advance(f"{len(INDEX)} distinct arrays")
    if not quick:
        paths = fetch(progress)
        count = sum(map(len, roster.values()))
        normalize(roster, paths, lambda n, detail: progress.update(n / count, detail))
        progress.advance(f"{count} entries across three sets")
    results = calculate(ROOT / "probes" if quick else WORK)
    progress.advance(f"{sum(len(r['estimates']) for r in results.values())} estimates")
    return results


def compare(actual, reference, path="results"):
    return receipt.compare(actual, reference, path, atol=1e-7, rtol=2e-7)


def reproduce(quick, progress):
    progress.start()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    results = run(quick, progress)
    reference = receipt.load(ROOT / "docs/evidence.json")
    matched = compare(results, reference)
    progress.advance(f"{matched} fields")
    from build_page import main as build_report

    build_report(WORK, results)
    receipt.finish(
        progress, WORK,
        "Intermediate-data reproduction" if quick else "Raw CEL reproduction",
        "Bundled normalized panel" if quick else "NCBI GEO and Bioconductor layouts",
        f"{len(INDEX)} distinct arrays", matched,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quick", action="store_true",
        help="Use the checked intermediate data included with the release.",
    )
    parser.add_argument("--plain", action="store_true", help="Print a log instead of a live dashboard.")
    args = parser.parse_args()
    with terminal(sys.stdout) as live:
        progress = Progress(stages(args.quick), live and not args.plain)
        try:
            reproduce(args.quick, progress)
        except KeyboardInterrupt:
            progress.fail(interrupted=True)
            raise SystemExit(130) from None
        except (AssertionError, ValueError, OSError, RuntimeError, ImportError) as exc:
            progress.fail()
            raise SystemExit(str(exc) or type(exc).__name__) from None
        except Exception:
            progress.fail()
            raise


if __name__ == "__main__":
    main()
