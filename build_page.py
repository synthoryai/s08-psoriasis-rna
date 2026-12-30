"""Render the public results, including the data behind both chart views."""

import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DOC = ROOT / "docs"
data = json.loads((DOC / "evidence.json").read_text())


def fmt(x, n=3):
    return f"{x:+.{n}f}".replace("-", "−")


def panel(key, caption, ticks, ref, rows, precision=3):
    left, right = ticks[0], ticks[-1]
    pct = lambda x: 100 * (x - left) / (right - left)
    labels = "".join(f"<span>{str(t).replace('-', '−')}</span>" for t in ticks)
    html = f'<div class="panel" id="{key}" style="--ref:{pct(ref):.4f}%"><p class="note">{caption}</p><div class="scale"><div>Comparison</div><div class="ticks">{labels}</div><div>Estimate and confidence interval</div></div>'
    for title, n, values, color in rows:
        m, l, h = values
        assert left <= l <= m <= h <= right
        a, b, c = (fmt(x, precision) for x in values)
        html += f'<div class="cohort"><div class="series"><strong>{title}</strong><span>{n}</span></div><div class="tracks" style="--ref:{pct(0 if key == "fractions" and color == "secondary" else ref):.5f}%" aria-hidden="true"><div class="line {color}"><i style="left:{pct(l):.5f}%;width:{pct(h) - pct(l):.5f}%"></i><b style="left:{pct(m):.5f}%"></b></div></div><div class="num {color}"><strong>{a}</strong><span>({b} to {c})</span></div></div>'
    return html + "</div>"


def table(head, rows):
    lines = [
        "<table><thead><tr>"
        + "".join('<th scope="col">' + h + "</th>" for h in head)
        + "</tr></thead><tbody>"
    ]
    for row in rows:
        lines.append(
            '<tr><th scope="row">'
            + str(row[0])
            + "</th>"
            + "".join(
                f'<td data-label="{label}">{v}</td>'
                for label, v in zip(head[1:], row[1:], strict=True)
            )
            + "</tr>"
        )
    return "".join(lines) + "</tbody></table>"


def main(output=DOC, evidence=data):
    fragments, rows = results(evidence)
    doc = (ROOT / "article.html").read_text(encoding="utf8")
    for key, value in fragments.items():
        doc = doc.replace("@@" + key + "@@", value)
    assert "@@" not in doc
    if output != DOC:
        doc = doc.replace('href="evidence.json"', 'href="results.json"')
    (output / "index.html").write_bytes(doc.encode())
    with (output / "estimates.csv").open("w", encoding="utf8", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerows(rows)


def results(data=data):
    a = data["original"]["estimates"]
    b = data["extension"]["estimates"]

    def get(cohort, term, mod="immune_minus_proliferation"):
        (r,) = [
            r
            for r in a
            if r["analysis"] == "primary"
            and r["cohort"] == cohort
            and r["term"] == term
            and r["module"] == mod
        ]
        return [r[k] * 100 for k in ("estimate", "lower", "upper")]

    def treatment(mod, arm):
        (r,) = [
            r
            for r in b
            if r["contrast"] == "change" and r["arm"] == arm and r["module"] == mod
        ]
        return [r[k] for k in ("estimate", "low", "high")]

    steps = []
    fractions = []
    for key, label in [("GSE137218", "Aarhus"), ("GSE201827", "ObePso-S")]:
        (n,) = {row["n"] for row in a if row["cohort"] == key and row["analysis"] == "primary"}
        for term, type_, name in [
            ("fractional_difference", "primary", "signed"),
            ("absolute_fraction_difference", "secondary", "absolute"),
        ]:
            steps.append(
                (label + " · " + name, str(n) + " participants", get(key, term), type_)
            )
        fractions.append(
            [
                label,
                *[
                    fmt(get(key, "fractional_residual", k)[0], 1) + "%"
                    for k in ("immune", "proliferation")
                ],
                fmt(get(key, "fractional_difference")[0], 1) + " pp",
            ]
        )
    names = {"immune": "Immune", "proliferation": "Proliferation", "gap": "Difference"}
    # Single-arm t intervals have df = participants minus one.
    sizes = []
    for arm in ("Secukinumab", "Placebo"):
        (df,) = {row["df"] for row in b if row["arm"] == arm}
        sizes.append(int(df) + 1)
    additive = [
        (
            label,
            f"{sizes[0]} vs {sizes[1]} participants",
            treatment(k, "difference"),
            "secondary" if k == "gap" else "primary",
        )
        for k, label in names.items()
    ]
    charts = panel(
        "fractions",
        "Immune minus proliferation in percentage points. Signed intervals use 99.17% coverage and fraction-magnitude intervals use nominal 95%. Dashed lines mark +15 for signed contrasts and zero for differences in magnitude.",
        [-60, -15, 30, 75, 120],
        15,
        steps,
        1,
    )
    charts += panel(
        "changes",
        "Change on secukinumab minus change on placebo, log₂ units, with nominal 95% intervals. Dashed line at zero. The last row compares the two treatment contrasts.",
        [-1.5, -1, -0.5, 0, 0.5, 1],
        0,
        additive,
    )
    rows = [
        [
            label,
            *[
                fmt(treatment(k, arm)[0])
                for arm in ("Secukinumab", "Placebo", "difference")
            ],
            " to ".join(fmt(x) for x in treatment(k, "difference")[1:]),
        ]
        for k, label in names.items()
    ]
    output = [
        [
            "series",
            "analysis",
            "term",
            "module",
            "omit",
            "unit",
            "confidence",
            "estimate",
            "low",
            "high",
            "baseline_gate",
            "numerical_gate",
        ]
    ]
    for r in a:
        frac = "fraction" in r["term"]
        output.append(
            [
                r["cohort"],
                r["analysis"],
                r["term"],
                r["module"],
                r["dropped_gene"],
                "fraction" if frac else "log2",
                r["ci"],
                *[
                    r[k]
                    for k in (
                        "estimate",
                        "lower",
                        "upper",
                        "baseline_gate",
                        "numerical_gate",
                    )
                ],
            ]
        )
    for r in b:
        output.append(
            [
                "GSE201827",
                r["arm"],
                r["contrast"],
                r["module"],
                "",
                "log2",
                0.95,
                r["estimate"],
                r["low"],
                r["high"],
                "",
                "",
            ]
        )
    for arm, terms in data["extension"]["ratio_pp"].items():
        for term, mods in terms.items():
            for mod, values in mods.items():
                output.append(
                    [
                        "GSE201827",
                        arm,
                        term,
                        mod,
                        "",
                        "pp"
                        if mod == "gap" or term == "W_minus_F" or arm == "difference"
                        else "percent",
                        0.95,
                        *values,
                        "",
                        data["extension"]["ratios_stable"],
                    ]
                )
    return dict(
        CHART=charts,
        FRAC=table(
            ["Treated cohort", "Immune", "Proliferation", "Signed difference"],
            fractions,
        ),
        ARMS=table(["Change", "Secukinumab", "Placebo", "Contrast", "95% CI"], rows),
    ), output


if __name__ == "__main__":
    main()
