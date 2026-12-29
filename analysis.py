"""Six-gene scores, prespecified triplets and exploratory four-array comparisons."""

from collections import defaultdict
import json, hashlib
from design import ROOT, WORK, read, design
from triplets import COHORTS, MARKERS, evaluate, donor_values, N, ADJUSTED
import numpy as np
from scipy.stats import t, ttest_ind

GENES = sum(MARKERS.values(), ())
ARMS = ["Secukinumab", "Placebo"]
ROLES = ["BL_LS", "BL_NL", "W12_LS", "W12_NL"]
KEYS = ["B", "W", "F", "change", "fixed_change", "NL_change"]
MODS = ["immune", "proliferation", "gap"]


def extract(roster, series, phase, folder):
    stamps = defaultdict(set)
    blocks = defaultdict(set)
    use = [s for s in roster[phase] if s["cohort"] == series]
    names = read(ROOT / "feature-map.tsv")
    lookup = {
        g: [
            x["feature_id"]
            for x in names
            if x["included"] == "1"
            and x["platform"] == use[0]["platform"]
            and x["gene"] == g
        ]
        for g in GENES
    }
    assert list(map(len, lookup.values())) == (
        [1] * 6 if series == "GSE137218" else [1, 1, 1, 4, 1, 3]
    )
    table = phase + "-" + series + ".tsv"
    probes = read(folder / table)
    roles = ROLES if phase == "extension" else ["BL_NL", "BL_LS", "W12_LS"]
    cells = defaultdict(dict)
    arms = {}
    for s, r, ref in zip(use, probes, read(ROOT / "probes" / table), strict=True):
        assert s["gsm"] == r["gsm"] == ref["gsm"] and ref["day"] == r["day"]
        d = s["donor"]
        arms[d] = s["arm"]
        stamps[d].add(r["day"])
        blocks[d].add(s["block"])
        for features in lookup.values():
            np.testing.assert_allclose(
                [float(r[k]) for k in features],
                [float(ref[k]) for k in features],
                rtol=0,
                atol=1e-6,
            )
        cells[d][s["role"]] = [
            np.mean([float(r[k]) for k in features]) for features in lookup.values()
        ]
    result = {}
    for arm in set(arms.values()):
        people = sorted(d for d in arms if arms[d] == arm)
        mat = np.array([[cells[d][k] for k in roles] for d in people])
        assert np.isfinite(mat).all()
        result[arm] = (
            people,
            mat,
            np.array([len(blocks[d]) == 1 for d in people]),
            np.array([len(stamps[d]) == 1 for d in people]),
        )
    return result


def original(roster, folder):
    out = {}
    rows = []
    for cohort, (n, seed) in COHORTS.items():
        ids, genes, same, _ = extract(roster, cohort, "original", folder)[ARMS[0]]
        assert len(ids) == n
        draw = np.random.default_rng(seed).integers(0, n, (N, n), dtype=np.int64)
        values = donor_values(genes)
        status, primary = evaluate(values, draw, cohort, "primary")
        rows.extend(primary)
        base = (genes[:, 1] - genes[:, 0]).mean(0)
        check = {
            "geneGaps": dict(zip(GENES, base)),
            "cxcl10Share": base[2] / sum(base[:3]),
            "indices": hashlib.sha256(draw.astype("<i8").tobytes()).hexdigest(),
        }
        if cohort == "GSE201827":
            assert same.sum() == 35
            more = np.random.default_rng(202612213).integers(0, 35, (N, 35))
            rows.extend(evaluate(values[same], more, cohort, "same_prefix_only")[1])
            linked = extract(roster, cohort, "extension", folder)[ARMS[0]][0]
            assert len(linked) == 33 and set(linked) < set(ids)
            use = values[np.isin(ids, linked)]
            check["restrictedOriginal"] = signed(use)
        for j, gene in enumerate(GENES):
            changed = drop_gene(values, genes, j)
            _, test = evaluate(changed, draw, cohort, "leave_one_gene_out", gene)
            rows.extend(r for r in test if r["term"] == "fractional_difference")
        # Exploratory participant omissions. Reset the cohort seed for each omitted person.
        samples = np.random.default_rng(seed).integers(0, n - 1, (N, n - 1))
        counts = np.zeros((N, n - 1), dtype=np.int16)
        np.add.at(counts, (np.arange(N)[:, None], samples), 1)
        estimates = []
        lower = []
        invalid = []
        for i in range(n):
            subset = np.delete(values, i, axis=0)
            estimates.append(signed(subset))
            bc = (counts @ subset.reshape(n - 1, 6) / (n - 1)).reshape(N, 3, 2)
            a = bc[:, 1] - bc[:, 0]
            b = bc[:, 2] - bc[:, 0]
            valid = (a > 0).all(1)
            invalid.append(int((~valid).sum()))
            frac = b[valid] / a[valid]
            lower.append(np.quantile(frac[:, 0] - frac[:, 1], ADJUSTED[0]))
        check["omitParticipant"] = dict(
            n=n,
            range=[min(estimates), max(estimates)],
            minimumLower=min(lower),
            notClearing=int(np.sum(np.array(lower) <= 0.15)),
            maxInvalid=max(invalid),
        )
        out[cohort] = check
    main = [
        r
        for r in rows
        if r["analysis"] == "primary" and r["term"] == "fractional_difference"
    ]
    assert len(main) == 2
    ok = all(r["baseline_gate"] and r["numerical_gate"] for r in main)
    result = "inconclusive"
    if ok:
        if all(r["lower"] > 0.15 for r in main):
            result = "supported"
        elif any(r["upper"] < 0.15 for r in main):
            result = "weakened"
    return dict(contrast=result, estimates=rows, diagnostics=out)


def signed(z):
    m = z.mean(0)
    f = (m[2] - m[0]) / (m[1] - m[0])
    return f[0] - f[1]


def drop_gene(values, genes, j):
    z = values.copy()
    k = j // 3
    z[:, :, k] = genes[:, :, [i for i in range(3 * k, 3 * k + 3) if i != j]].mean(2)
    return z


def contrasts(z):
    ls, nl, ls12, nl12 = z.transpose(1, 0, 2)
    b = ls - nl
    w = ls12 - nl12
    f = ls12 - nl
    x = np.stack([b, w, f, w - b, f - b, f - w], axis=1)
    return np.concatenate([x, (x[:, :, :1] - x[:, :, 1:])], axis=2)


def interval(groups, alpha=0.05):
    v = [np.var(x, ddof=1) / len(x) for x in groups]
    df = sum(v) ** 2 / sum(q * q / (len(x) - 1) for q, x in zip(v, groups))
    delta = groups[0].mean() - (groups[1].mean() if len(groups) > 1 else 0)
    h = t.ppf(1 - alpha / 2, df) * np.sqrt(sum(v))
    p = 2 * t.sf(abs(delta) / np.sqrt(sum(v)), df)
    if len(groups) == 2:
        independent = ttest_ind(*groups, equal_var=False)
        ci = independent.confidence_interval(1 - alpha)
        np.testing.assert_allclose(
            [delta - h, delta + h, p], [ci.low, ci.high, independent.pvalue], atol=1e-11
        )
    return dict(estimate=delta, low=delta - h, high=delta + h, df=df, p=p)


def extension(roster, folder):
    sample = extract(roster, "GSE201827", "extension", folder)
    genes = [sample[arm][1] for arm in ARMS]
    mats = [contrasts(donor_values(x)) for x in genes]
    assert [len(x) for x in mats] == [33, 22]
    table = []
    for k, key in enumerate(KEYS):
        for j, mod in enumerate(MODS):
            groups = [x[:, k, j] for x in mats]
            for arm, group in zip(
                ARMS + ["difference"], [[groups[0]], [groups[1]], groups]
            ):
                table.append(dict(contrast=key, module=mod, arm=arm, **interval(group)))
    same = [m[sample[arm][3], 3, 2] for arm, m in zip(ARMS, mats)]
    sensitivity = {
        "sameDay": dict(n=list(map(len, same)), **interval(same)),
        "omitGene": {},
        "genes": {},
    }
    for j, g in enumerate(GENES):
        groups = [contrasts(drop_gene(donor_values(x), x, j))[:, 3, 2] for x in genes]
        omission = interval(groups, 0.05 / 6)
        omission["p_nominal"] = omission.pop("p")
        omission["p_bonferroni"] = min(1.0, 6 * omission["p_nominal"])
        omission["confidence"] = 1 - 0.05 / 6
        sensitivity["omitGene"][g] = omission
        sensitivity["genes"][g] = interval(
            [(x[:, 2, j] - x[:, 3, j]) - (x[:, 0, j] - x[:, 1, j]) for x in genes]
        )
    return dict(estimates=table, sensitivity=sensitivity, **fractions(mats))


def fractions(mats):
    arms = ARMS
    mods = MODS
    groups = [m[:, 3, 2] for m in mats]
    loo = [np.mean(np.delete(groups[0], i)) - groups[1].mean() for i in range(33)] + [
        groups[0].mean() - np.mean(np.delete(groups[1], i)) for i in range(22)
    ]
    rng = np.random.Generator(np.random.PCG64(20261229))

    def sample(m):
        n = len(m)
        idx = rng.integers(0, n, (100000, n))
        x = m[:, :3, :2]
        draws = np.vstack(
            [
                x.mean(0)[None],
                np.concatenate([x[u].mean(1) for u in np.array_split(idx, 100)]),
            ]
        )
        # Check paired resampling by replacing drawn indices with frequency weights.
        counts = np.vstack([np.bincount(z, minlength=n) for z in idx])
        assert np.allclose(
            draws[1:].reshape(-1, 6), counts @ x.reshape(n, 6) / n, atol=1e-12, rtol=0
        )
        return draws

    draws = np.stack([sample(x) for x in mats])
    ok = (draws[:, :, 0, :] > 0).all(axis=(0, 2))
    assert ok[0]
    bounds = np.quantile(draws[:, 1:, 0, :], 0.025, axis=1)
    valid = bool((bounds > 0.25).all() and (~ok).sum() <= 100000 / 240)
    r = draws[:, ok, 1:, :] / draws[:, ok, :1, :]
    arr = np.concatenate([r, (r[0] - r[1])[None]])
    arr = np.concatenate([arr, (arr[:, :, 0] - arr[:, :, 1])[:, :, None, :]], axis=2)
    arr = (
        np.concatenate(
            [arr, (arr[:, :, :, 0] - arr[:, :, :, 1])[:, :, :, None]], axis=3
        )
        * 100
    )
    ratio = {}
    for i, a in enumerate(arms + ["difference"]):
        ratio[a] = {}
        for j, k in enumerate(["W", "F", "W_minus_F"]):
            ratio[a][k] = {}
            for l, m in enumerate(mods):
                z = arr[i, :, j, l]
                ratio[a][k][m] = [z[0], *np.quantile(z[1:], [0.025, 0.975])]
    return dict(
        leaveOneOut=[min(loo), max(loo)],
        ratios_stable=valid,
        baseline_lower=bounds.tolist(),
        bad_draws=int((~ok).sum()),
        ratio_pp=ratio,
    )


def calculate(folder):
    roster = design()
    out = dict(original=original(roster, folder), extension=extension(roster, folder))
    (WORK / "results.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    return out


if __name__ == "__main__":
    calculate(WORK)
