# Psoriasis RNA changes after secukinumab

[Interactive research note](https://synthoryai.github.io/s08-psoriasis-rna/) · [Analysis specification](METHODS.md) · [Estimates](docs/estimates.csv) · [Complete results](docs/evidence.json) · [Reproduction checks](https://github.com/synthoryai/s08-psoriasis-rna/actions)

The immune and proliferation scores retained different fractions of their starting gaps. In the placebo comparison, the two gaps narrowed by almost the same number of log₂ units, with substantial uncertainty about the difference.

The original signed immune-minus-proliferation contrasts were +74.7 and +59.1 percentage points. The secondary complete-case treatment contrast was −0.011 log₂ units (95% CI −0.590 to +0.568). Neither equivalence nor preferential narrowing is established. Only 33/54 active and 22/28 placebo participants had complete public arrays.

## Reproduction

Use 64-bit Python 3.13 in an isolated environment. Run these commands from a fresh directory. Use the Python executable from the activated environment. Do not use Python optimization flags because the checks require assertions.

```sh
git clone https://github.com/synthoryai/s08-psoriasis-rna.git
cd s08-psoriasis-rna
python -m venv .venv
# In PowerShell use .\.venv\Scripts\Activate.ps1 in place of the next line.
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py --quick
python build_page.py
python -m unittest -v
git diff --exit-code -- docs
```

This offline analysis after dependency installation recalculates the published estimates from [normalized array features](probes/). It omits download and RMA preprocessing. It compares the results with the public JSON, then rebuilds the figure and CSV from the checked release. Continuous results allow absolute differences up to 1e−7 or relative differences up to 2e−7. Counts and decisions must match exactly.

### Full run

Run from the repository root with the same Python environment. Allow 12 GB of free disk and 16 GB of RAM. Python retrieves the 271 unique CEL files (2.26 GB) and two [platform designs](layouts.json) (420 MB). The SQLite and serialized array layouts are read as data. No separate runtime or manual conversion is needed.

~~~sh
python reproduce.py
python verify_annotations.py
python build_page.py
python -m unittest -v
git diff --exit-code -- docs
~~~

The terminal displays progress and elapsed time. Use --plain for a line log. Open work/index.html for the recalculated figures, work/estimates.csv for estimates and work/results.json for the complete run. The separate page build regenerates docs/ from the published reference. The 370 entries in the three sets correspond to 271 distinct arrays because 99 are reused. Each full run recomputes normalization from the CEL files even when verified downloads are cached.

The [annotation check](verify_annotations.py) uses about 1.09 GB of additional public data. It independently regenerates the probe map from GEO, checks the Clariom assignments against Bioconductor and requires byte-for-byte agreement with the fixed map. It can be run separately using Python 3.13 with SQLite deserialization support.

The full workflow rebuilds the original 150-array and secondary 220-array sample sets, verifies the 99 overlapping files through their shared [manifest](inputs.json) and compares all 3,860 retained measurements after reprocessing. Both paths use the [fixed platform map](feature-map.tsv). Downloaded studies and intermediates remain under the ignored work/ folder. The recalculated results are in work/results.json. A rerun rechecks cached downloads. If a data host is unavailable, try again later. Investigate a failed checksum before considering any new release.

Automated jobs check the intermediate-data analysis and platform annotations on pushes. The [historical Windows run](https://github.com/synthoryai/s08-psoriasis-rna/actions/runs/52621234500) covers the earlier Bioconductor implementation. Use manual dispatch for a full CEL check of the Python revision. Check the revision and job name on each run. See [sources and decisions](METHODS.md). The original investigators and participants made this secondary analysis possible. Respect the source repositories’ usage conditions. This study is for research only.
