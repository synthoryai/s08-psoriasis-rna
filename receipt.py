"""Strict result comparisons and traceable, local-only execution receipts."""

import html
import json
import math
import os
from numbers import Real
from pathlib import Path
import platform
import subprocess


ROOT = Path(__file__).resolve().parent


def distinct(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate key: {key}")
        result[key] = value
    return result


def load(path):
    return json.loads(path.read_text(encoding="utf8"), object_pairs_hook=distinct)


def compare(actual, reference, path="results", *, atol=0.0, rtol=0.0):
    """Count matching scalar fields. Reject changed structures, types and nonfinite data."""
    def child(value, expected, label):
        return compare(value, expected, path + label, atol=atol, rtol=rtol)

    if isinstance(reference, dict):
        if not isinstance(actual, dict) or actual.keys() != reference.keys():
            raise ValueError(f"Field set changed at {path}")
        return sum(child(actual[k], v, "." + k) for k, v in reference.items())
    if isinstance(reference, list):
        if not isinstance(actual, list) or len(actual) != len(reference):
            raise ValueError(f"List changed at {path}")
        return sum(child(actual[i], v, f"[{i}]") for i, v in enumerate(reference))
    if isinstance(reference, float):
        if (isinstance(actual, bool) or not isinstance(actual, Real) or not math.isfinite(actual)
                or not math.isfinite(reference)
                or not math.isclose(actual, reference, abs_tol=atol, rel_tol=rtol)):
            raise ValueError(f"Numerical mismatch at {path}")
    elif type(actual) is not type(reference) or actual != reference:
        raise ValueError(f"Value or type mismatch at {path}")
    return 1


def revision():
    def git(*args):
        return subprocess.check_output(
            ["git", *args], cwd=ROOT, stderr=subprocess.DEVNULL, timeout=15
        ).decode("utf8").strip()

    try:
        if Path(git("rev-parse", "--show-toplevel")).resolve() == ROOT:
            commit = git("rev-parse", "HEAD")
            dirty = git("status", "--porcelain", "--untracked-files=normal")
            return commit + (" (local modifications)" if dirty else "")
    except (OSError, subprocess.SubprocessError, UnicodeError):
        pass
    return "unknown (no Git revision available)"


def finish(progress, output, level, source, samples, matched):
    """Attach the mode and revision only to the freshly rendered report."""
    if not matched:
        raise ValueError("No verifiable fields")
    actions = os.getenv("GITHUB_ACTIONS", "").lower() == "true"
    fields = [
        ("Verification level", level),
        ("Data source", source),
        ("Samples", samples),
        ("Matched results", f"100% ({matched} published fields)"),
        ("Execution environment", "GitHub Actions" if actions else f"Local ({platform.system()})"),
        ("Source revision", revision()),
    ]
    if actions and os.getenv("GITHUB_RUN_ID") and os.getenv("GITHUB_REPOSITORY"):
        fields.append(("Run", "https://github.com/" + os.environ["GITHUB_REPOSITORY"]
                       + "/actions/runs/" + os.environ["GITHUB_RUN_ID"]))
    page = output / "index.html"
    doc = page.read_text(encoding="utf8")
    if "<main>" not in doc:
        raise ValueError("Missing report container")
    label = '<aside class="receipt" aria-label="Computation receipt"><strong>Computed results</strong>'
    for key, value in fields:
        label += "<div>" + html.escape(key) + " · " + html.escape(value) + "</div>"
    label += "</aside>"
    page.write_bytes(doc.replace("<main>", "<main>" + label, 1).encode())
    progress.advance()
    progress.summary(fields + [("Report", f"{output.name}/index.html")])
