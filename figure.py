"""Draw two linked views of the FUS comparison from the released tables."""

import csv

from sources import ROOT

out = ROOT / "results"
with (out / "contrast.csv").open() as f:
    rows = [
        r
        for r in csv.DictReader(f)
        if r["state_a"] == "condensed" and r["state_b"] == "dispersed"
    ]
with (out / "sensitivity.csv").open() as f:
    splits = [r for r in csv.DictReader(f) if r["test"] == "condensed_halves"]
ink = "#112f42"
gray = "#506777"
teal = "#007d71"
orange = "#ae4e21"
grid = "#d9e4e9"
svg = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="530" viewBox="0 0 1060 530" role="img" aria-labelledby="title desc">',
    '<title id="title">A small display enlarges the apparent difference between FUS ensembles</title>',
    '<desc id="desc">At three models per condition the gap is 13.03 angstroms. The full reference gives 4.54. Two halves of one condition can also look this far apart.</desc>',
    '<rect width="1060" height="530" rx="20" fill="#f8fbfc"/>',
    '<g font-family="Arial, Helvetica, sans-serif">',
]


def label(x, y, t, size=17, color=ink, align="start", bold=400):
    svg.append(
        f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{align}" font-weight="{bold}">{t}</text>'
    )


def line(x, y, u, v, color, width=1, dash="none"):
    svg.append(
        f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash}"/>'
    )


def dot(x, y, color, r=5):
    svg.append(
        f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}" stroke="white" stroke-width="1.4"/>'
    )


label(40, 46, "How far apart do two FUS ensembles look?", 29, ink, "start", 700)
label(
    40,
    79,
    "Mean Wasserstein distance across held-out landmark pairs (Å). Each condition is compressed separately.",
    18,
    gray,
)
label(40, 133, "A   Condensed versus dispersed", 21, ink, "start", 700)
label(588, 133, "B   Two halves of one condensed record", 21, ink, "start", 700)
y = lambda value: 423 - float(value) * 8.2
for t in (0, 5, 10, 15, 20, 25, 30):
    line(75, y(t), 400, y(t), grid)
    label(60, y(t) + 6, t, 16, gray, "end")
for i, row in enumerate(rows):
    label(85 + i * 76, 450, row["k"], 16, gray, "middle")
label(237, 485, "Models per condition", 17, gray, "middle")
for field, color, name in [
    ("random_A", orange, "Random"),
    ("sketch_A", teal, "Learned"),
    ("reference_A", ink, "Full"),
]:
    for i, r in enumerate(rows):
        x = 85 + i * 76
        if i:
            line(
                x - 76,
                y(rows[i - 1][field]),
                x,
                y(r[field]),
                color,
                3,
                "6 4" if field == "reference_A" else "none",
            )
        if field != "reference_A":
            dot(x, y(r[field]), color, 5.5)
    label(
        408, y(rows[-1][field]) + 5, f"{name}  {float(rows[-1][field]):.2f}", 16, color
    )
X = lambda v: 612 + float(v) * 24
for t in (0, 4, 8, 12, 16):
    line(X(t), 175, X(t), 423, grid)
    label(X(t), 450, t, 16, gray, "middle")
for i, r in enumerate(splits):
    yy = 192 + i * 23
    a, b = X(r["reference_A"]), X(r["sketch_A"])
    line(a, yy, b, yy, "#afc3ca", 2)
    dot(a, yy, ink, 5.5)
    dot(b, yy, teal, 5.5)
label(666, 172, "Full halves", 16, ink, "middle", 700)
label(926, 172, "Three per half", 16, teal, "middle", 700)
label(804, 485, "Each row is one random split", 17, gray, "middle")
svg.append("</g></svg>")
(out / "fus.svg").write_text("\n".join(svg) + "\n")
