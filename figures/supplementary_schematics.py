"""Schematic Supplementary Figures S1-S4."""
from pathlib import Path

import logging
import matplotlib
matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

DEST = Path(__file__).resolve().parent / "output"
PAPER = "#FFFFFF"
SOFT = "#F3F6F4"
GRID = "#DDE5E2"
INK = "#172629"
SUBTLE = "#445553"
BLUE = "#126B67"
PALE_BLUE = "#E4F0EB"
ORANGE = "#A84134"
GRAY = "#687577"
DPI = 350
WIDTH = 7.12

plt.rcParams.update({
    "font.family": ["Arial","Liberation Sans"],
    "font.size": 9,
    "text.color": INK,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})


def single_canvas(height):
    fig = plt.figure(figsize=(WIDTH, height), facecolor=PAPER)
    ax = fig.add_axes([.028, .025, .944, .95], xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    return fig, ax


def label(ax, x, y, text, size=9, color=INK, weight="normal", ha="left", va="center"):
    return ax.text(x, y, text, ha=ha, va=va, color=color, fontsize=size, fontweight=weight)


def line(ax, xa, xb, y, *, color=GRID, width=.7, ls="-"):
    ax.plot([xa, xb], [y, y], color=color, linewidth=width, linestyle=ls,
            solid_capstyle="round", zorder=1)


def patch(ax, x, y, w, h, face=SOFT, edge=GRID):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                               boxstyle="round,pad=.004,rounding_size=.011",
                               facecolor=face, edgecolor=edge, linewidth=.75))


def save(fig, number):
    for extension in ("png", "pdf", "svg"):
        fig.savefig(DEST / f"FigureS{number - 4}.{extension}", dpi=DPI, facecolor=PAPER)
    plt.close(fig)


def dose_tracks(ax, positions, doses, first_y, step, y_label, label_x, row_title):
    for x, dose in zip(positions, doses):
        label(ax, x, y_label, dose, size=8.4, weight="semibold", ha="center")
    for i in range(1, len(doses) - 1):
        y = first_y - step * (i - 1)
        label(ax, label_x, y, f"{row_title} {doses[i]}", size=8.4, weight="medium")
        line(ax, positions[0], positions[-1], y, color=GRID)
        ax.plot(positions, np.full(len(doses), y), "o", color=GRAY,
                markersize=3.0, linestyle="", zorder=2)
        line(ax, positions[i-1], positions[i+1], y, color=BLUE, width=1.3)
        ax.plot([positions[i-1], positions[i+1]], [y, y], "s",
                color=BLUE, markersize=5.7, linestyle="", zorder=3)
        ax.plot(positions[i], y, "D", markerfacecolor=PAPER, markeredgecolor=ORANGE,
                markeredgewidth=1.2, markersize=5.8, linestyle="", zorder=4)
    endpoint_y = first_y - step * (len(doses) - 2)
    label(ax, label_x, endpoint_y, "Global endpoints", size=8.4, weight="medium")
    line(ax, positions[0], positions[-1], endpoint_y, color=GRAY, width=1.1, ls=(0, (3, 2)))
    ax.plot([positions[0], positions[-1]], [endpoint_y, endpoint_y], "^",
            color=GRAY, markersize=6.0, linestyle="", zorder=3)


def dose_geometry():
    fig, ax = single_canvas(4.85)
    gsm = ("0.01", "0.1", "1", "10")
    u2os = ("0.00318", "0.01004", "0.03174", "0.10029",
            "0.31691", "1.00144", "3.16456", "10")
    label(ax, .027, .971, "a   GSM7056151 | Four measured concentrations", weight="bold", size=10.2)
    label(ax, .027, .654, "b   GSE176150 | Eight measured U2OS concentrations", weight="bold", size=10.2)
    label(ax, .027, .899, "Dose (µM)", size=8.4, weight="semibold")
    label(ax, .027, .588, "Dose (µM)", size=8.4, weight="semibold")
    dose_tracks(ax, np.linspace(.215, .967, 4), gsm, .841, .053, .899, .027, "Query")
    dose_tracks(ax, np.linspace(.215, .967, 8), u2os, .527, .058, .588, .027, "Query")
    items = [
        (.15, "s", BLUE, BLUE, "Nearest anchors"),
        (.41, "D", PAPER, ORANGE, "Query dose"),
        (.63, "^", GRAY, GRAY, "Global endpoint anchors"),
    ]
    for x, shape, fill, edge, text in items:
        ax.plot(x, .105, marker=shape, linestyle="", markersize=6.3,
                markerfacecolor=fill, markeredgecolor=edge)
        label(ax, x+.019, .105, text, size=8.55)
    label(ax, .027, .029, "Dose columns are ordered by concentration. Spacing is categorical.",
          size=8.0, color=SUBTLE)
    save(fig, 5)


def support_badges(ax, bounds, titles, values, row_y, title_y):
    for (left, right), title, value in zip(bounds, titles, values):
        w = right - left
        patch(ax, left, row_y-.036, w, .103, face=SOFT)
        label(ax, left+.015, title_y, title, size=8.5, weight="medium")
        label(ax, left+.015, row_y, value, size=13.0, color=BLUE, weight="semibold")


def support_provenance():
    fig, ax = single_canvas(4.55)
    label(ax, .024, .965, "a   Presence of deposited treatment and vehicle groups", weight="bold", size=10.0)
    support_badges(ax, [(.024, .498), (.518, .976)],
                   ["Monotherapy groups present", "Vehicle groups present"],
                   ["518 / 528", "6 / 6"], .831, .872)
    label(ax, .024, .731, "10 missing monotherapy groups remain recorded by label and dose.", size=8.55, color=SUBTLE)

    label(ax, .024, .635, "b   Planned and available comparisons", weight="bold", size=10.0)
    x_labels = (.028, .605, .774, .968)
    for x, head, align in zip(x_labels, ("Grid", "Available", "Unavailable", "Planned"),
                              ("left", "right", "right", "right")):
        label(ax, x, .568, head, size=8.45, weight="semibold", ha=align)
    for y, values in zip((.509, .459, .409), [
        ("Rule × policy losses", "1,500", "84", "1,584"),
        ("Paired policy contrasts", "738", "54", "792"),
        ("Vehicle comparisons", "261", "3", "264"),
    ]):
        line(ax, .024, .976, y+.024)
        for x, value, align in zip(x_labels, values, ("left", "right", "right", "right")):
            label(ax, x, y, value, size=8.65, ha=align)

    label(ax, .024, .318, "c   Labels available for each comparison", weight="bold", size=10.0)
    column_labels = (.028, .756, .963)
    label(ax, column_labels[0], .249, "Comparison and data requirement", size=8.45, weight="semibold")
    label(ax, column_labels[1], .249, "0.1 µM", size=8.45, weight="semibold", ha="right")
    label(ax, column_labels[2], .249, "1 µM", size=8.45, weight="semibold", ha="right")
    for y, (name, support, q01, q1) in zip((.177, .091), [
        ("Anchor-policy comparison", "Both policies and vehicle", "123 / 132", "123 / 132"),
        ("Drug matching across labels", "All 48 comparisons and the target vehicle", "118 / 132", "119 / 132"),
    ]):
        line(ax, .024, .976, y+.036)
        label(ax, column_labels[0], y+.008, name, size=8.7, weight="medium")
        label(ax, column_labels[0], y-.020, support, size=8.0, color=SUBTLE)
        label(ax, column_labels[1], y, q01, size=9.0, weight="semibold", color=BLUE, ha="right")
        label(ax, column_labels[2], y, q1, size=9.0, weight="semibold", color=BLUE, ha="right")
    label(ax, .024, .013, "Counts describe data availability, not independent biological replicates.",
          size=8.0, color=SUBTLE)
    save(fig, 6)


def process_box(ax, left, y, width, title, details):
    patch(ax, left, y, width, .138)
    label(ax, left+.016, y+.103, title, weight="semibold", size=9.05)
    for i, text in enumerate(details):
        label(ax, left+.016, y+.065-i*.031, text, color=SUBTLE, size=8.0)


def vertical_arrow(ax, x, top, bottom):
    ax.annotate("", (x, bottom), xytext=(x, top),
                arrowprops={"arrowstyle": "-|>", "linewidth": .85, "color": GRAY,
                            "shrinkA": 0, "shrinkB": 0})


def endpoint_provenance():
    fig, ax = single_canvas(4.70)
    lefts = (.024, .518)
    w = .458
    label(ax, lefts[0], .970, "a   GSM7056151 assigned-cell endpoint", size=10.0, weight="bold")
    label(ax, lefts[1], .970, "b   GSE176150 U2OS bulk-well endpoint", size=10.0, weight="bold")
    for left, panels in zip(lefts, [
        [
            ("Normalize each assigned cell", ["For positive-library cells, divide by", "the sum over all 58,347 features."]),
            ("Average cells within group", ["Equal weight by cell within context,", "replicate label, drug and dose."]),
            ("Build fixed reference prediction", ["Use anchors from the same replicate label", "or, for drug matching, the opposite label."]),
            ("Summarize query errors", ["MSE over all features. Weight", "labels equally."]),
        ],
        [
            ("Normalize each annotated well", ["For positive-library wells, divide by", "the sum over 58,691 non-ERCC features."]),
            ("Average wells, then plates", ["Within each drug/dose, average wells", "within plate, then three plates per preparation."]),
            ("Build fixed reference prediction", ["Use drug-matched or other-drug", "anchors from the same preparation."]),
            ("Summarize query errors", ["MSE over non-ERCC features. Average", "six queries per drug, then 14 drugs per preparation."]),
        ],
    ]):
        for i, ((heading, details), y) in enumerate(zip(panels, (.776, .593, .410, .227))):
            process_box(ax, left, y, w, heading, details)
            if i != len(panels)-1:
                vertical_arrow(ax, left+w/2, y-.004, y-.036)
    for left, start, end in [
        (lefts[0], "Two replicate labels per condition.", "Their preparation history is unresolved."),
        (lefts[1], "The complete panel has three preparations.", "Preparations are treated as independent, as reported."),
    ]:
        patch(ax, left, .084, w, .085, face=PALE_BLUE)
        label(ax, left+.016, .138, start, weight="semibold", size=8.3)
        label(ax, left+.016, .106, end, color=SUBTLE, size=7.9)
    label(ax, .024, .025, "Each screen is scored on its own features.",
          color=SUBTLE, size=8.1)
    save(fig, 7)





def evidence_chronology():
    fig, ax = single_canvas(4.35)
    label(ax, .024, .966, "a   GSE176150 fixed-reference evaluation", size=10.2, weight="bold")
    label(ax, .024, .904, "Earlier GSM7056151 evidence informed the source and primary rule.", size=8.6, color=SUBTLE)
    x0, dx, width = .024, .245, .215
    stages = [
        ("Select study and rule", ["Use the public U2OS", "screen and choose", "concentration-linear", "interpolation as primary."]),
        ("Specify protocol", ["Fix same-preparation", "anchors, complete-panel", "requirements and the", "preparation sign test."]),
        ("Acquire and evaluate", ["Use the nine source", "plate files and carry out", "the fixed-reference", "comparison."]),
        ("Check arithmetic", ["Recompute selected", "losses and group means", "with a separate", "implementation."]),
    ]
    for i, (heading, lines) in enumerate(stages):
        left = x0 + i*dx
        patch(ax, left, .53, width, .283, face=SOFT if i != 1 else PALE_BLUE)
        label(ax, left+.013, .767, heading, size=8.5, weight="semibold")
        for j, text in enumerate(lines):
            label(ax, left+.013, .706-j*.043, text, size=7.9, color=SUBTLE)
        if i != len(stages)-1:
            ax.annotate("", (left+dx-.004, .671), xytext=(left+width+.004, .671),
                        arrowprops={"arrowstyle": "-|>", "color": GRAY,
                                    "linewidth": .8, "shrinkA": 0, "shrinkB": 0})
    label(ax, .024, .467, "Protocol and completeness rules were fixed before expression-file acquisition.",
          size=8.55, color=BLUE, weight="semibold")

    label(ax, .024, .36, "b   Experimental and scoring hierarchy", size=10.2, weight="bold")
    for left, title, details in [
        (.024, "Culture preparation",
         ["Three reported preparations contribute one sign each."]),
        (.518, "Within each preparation",
         ["Three plates · 14 drugs · six interior doses."]),
    ]:
        patch(ax, left, .101, .458, .190, face=SOFT)
        label(ax, left+.015, .240, title, size=9.0, weight="semibold")
        label(ax, left+.015, .174, details[0], size=7.8, color=SUBTLE)
    label(ax, .024, .035, "Wells and plates contribute to the preparation means. The sign test uses the preparation contrasts.",
          size=8.1, color=SUBTLE)
    save(fig, 8)






def draw_schematics():
    dose_geometry()
    support_provenance()
    endpoint_provenance()
    evidence_chronology()

