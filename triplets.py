"""Execute frozen S08 donor-triplet contrasts and PCG64 percentile intervals."""

import numpy as np


MARKERS = {
    "immune": ("CD3D", "CD3E", "CXCL10"),
    "proliferation": ("MKI67", "MCM2", "TOP2A"),
}
ROLES = {("BL", "NL"): "NL0", ("BL", "LS"): "LS0", ("W12", "LS"): "LS12"}
COHORTS = {"GSE137218": (14, 202612211), "GSE201827": (36, 202612212)}
N = 100_000
ADJUSTED = (1 / 240, 239 / 240)
NOMINAL = (0.025, 0.975)


def donor_values(genes):
    # Donor, specimen (NL0, LS0, LS12), module (immune, proliferation).
    return np.stack(
        [genes[:, :, :3].mean(axis=2), genes[:, :, 3:].mean(axis=2)], axis=2
    )


def differences(values):
    nl, ls, week = [values[:, role, :] for role in (0, 1, 2)]
    return np.stack([ls - nl, week - nl, week - ls], axis=1)


def boot_means(values, indices):
    return values.mean(axis=0), values[indices].mean(axis=1)


def statistic(point, boot, probability):
    low, high = np.quantile(boot, probability, method="linear")
    return float(point), float(low), float(high)


def evaluate(values, indices, cohort, analysis, dropped=""):
    point, boot = boot_means(differences(values), indices)
    base, residual, change = point
    baseline_boot = boot[:, 0, :]
    residual_boot = boot[:, 1, :]
    denominator_valid = (baseline_boot > 0).all(axis=1)
    invalid_count = int((~denominator_valid).sum())
    adjusted_lower = np.quantile(baseline_boot, ADJUSTED[0], axis=0, method="linear")
    gate_stable = bool((base > 0).all() and invalid_count * 240 <= len(indices))
    gate_baseline = bool((adjusted_lower > 0.25).all())
    info = {
        "cohort": cohort,
        "analysis": analysis,
        "dropped_gene": dropped,
        "n": len(values),
        "bootstrap_nonpositive_denominators": invalid_count,
        "baseline_gate": gate_baseline,
        "numerical_gate": gate_stable,
    }
    rows = []

    def add(term, module, p, b, quantiles):
        effect, lower, upper = statistic(p, b, quantiles)
        rows.append(
            {
                **info,
                "term": term,
                "module": module,
                "ci": quantiles[1] - quantiles[0],
                "estimate": effect,
                "lower": lower,
                "upper": upper,
            }
        )

    for i, name in enumerate(MARKERS):
        add("baseline_gap", name, base[i], baseline_boot[:, i], ADJUSTED)
        add("signed_residual", name, residual[i], residual_boot[:, i], NOMINAL)
        add("treatment_change", name, change[i], boot[:, 2, i], NOMINAL)
    add(
        "signed_residual_difference",
        "immune_minus_proliferation",
        residual[0] - residual[1],
        residual_boot[:, 0] - residual_boot[:, 1],
        NOMINAL,
    )
    if (base > 0).all() and denominator_valid.any():
        frac = residual / base
        draws = residual_boot[denominator_valid] / baseline_boot[denominator_valid]
        for i, name in enumerate(MARKERS):
            add("fractional_residual", name, frac[i], draws[:, i], NOMINAL)
        # Ratios may be reported descriptively on a failed gate. They cannot determine the verdict.
        add(
            "fractional_difference",
            "immune_minus_proliferation",
            frac[0] - frac[1],
            draws[:, 0] - draws[:, 1],
            ADJUSTED if analysis == "primary" else NOMINAL,
        )
        add(
            "absolute_fraction_difference",
            "immune_minus_proliferation",
            abs(frac[0]) - abs(frac[1]),
            np.abs(draws[:, 0]) - np.abs(draws[:, 1]),
            NOMINAL,
        )
    return info, rows
