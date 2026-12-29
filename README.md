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

Use Python 3.13 and R with the Bioconductor packages listed in the run instructions. The full run downloads 271 distinct Affymetrix CEL files (2.26 GB), verifies their hashes and normalizes three array sets. Allow at least 12 GB free disk and 16 GB RAM. The recorded local run used R 4.6.2, Biobase 2.74.1, oligo 1.78.0, affy 1.92.0, affyio 1.84.0, pd.clariom.d.human 3.14.1, hgu133plus2cdf 2.18.0 and preprocessCore 1.76.0. Use a fresh compatible Bioconductor library. Run the following from the repository root. The [installation script](install.R) checks the array software, including DelayedArray, before installing the two platform databases.

```sh
python verify_annotations.py
Rscript --vanilla install.R
python reproduce.py
python build_page.py
python -m unittest -v
git diff --exit-code -- docs
```

The [annotation check](verify_annotations.py) uses about 1.09 GB of additional public data. It independently regenerates the probe map from GEO, checks the Clariom assignments against Bioconductor and requires byte-for-byte agreement with the fixed map. It can be run separately using Python 3.13 with SQLite deserialization support.

The full workflow rebuilds the original 150-array and secondary 220-array sample sets, verifies the 99 overlapping files through their shared [manifest](inputs.json) and compares all 3,860 retained measurements after reprocessing. Both paths use the [fixed platform map](feature-map.tsv). Downloaded studies and intermediates remain under the ignored work/ folder. The recalculated results are in work/results.json. A rerun rechecks cached downloads. If a data host is unavailable, try again later. Investigate a failed checksum before considering any new release.

Automated jobs check the intermediate-data analysis and platform annotations on pushes. The full CEL workflow passed both locally and on a [clean Windows runner](https://github.com/synthoryai/s08-psoriasis-rna/actions/runs/52621234500). Run it again through the manual GitHub Actions workflow. See [sources and decisions](METHODS.md). The original investigators and participants made this secondary analysis possible. Respect the source repositories’ usage conditions. This study is for research only.
