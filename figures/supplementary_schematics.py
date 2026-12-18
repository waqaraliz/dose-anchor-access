"""Supplementary Figures S1-S4 (dose pairs, data coverage, endpoints, U2OS design)."""
from common import *
from matplotlib.patches import FancyBboxPatch, Circle

mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"] = "standard"
FW = 7.09
DOT = "#5B666B"                    # measured-dose markers, as in Fig. 2a
PALE = "#EEF6F4"                   # pale teal panel fill


def canvas(h):
    fig = plt.figure(figsize=(FW, h))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    return fig, ax


def title(fig, y, letter, text, x=0.02):
    fig.text(x, y, letter, fontsize=10, fontweight="bold", va="top", color=INK)
    fig.text(x + 0.035, y, text, fontsize=8.5, fontweight="bold", va="top", color=INK)


def box(ax, x, y, w, h, fc="white", ec=LIGHT, lw=0.9, r=0.012):
    fig = ax.figure; asp = fig.get_figwidth() / fig.get_figheight()
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                mutation_aspect=asp, fc=fc, ec=ec, lw=lw, zorder=1))


def badge(ax, x, y, n, color=TEAL, rad=0.013):
    fig = ax.figure; asp = fig.get_figwidth() / fig.get_figheight()
    from matplotlib.patches import Ellipse
    ax.add_patch(Ellipse((x, y), 2 * rad, 2 * rad * asp, fc=color, ec="none", zorder=3))
    ax.text(x, y, str(n), ha="center", va="center", fontsize=7, fontweight="bold", color="white", zorder=4)


def arrow(ax, x0, y0, x1, y1, c=GUIDE, lw=1.1):
    ax.annotate("", (x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>,head_length=0.45,head_width=0.22", color=c, lw=lw, shrinkA=0, shrinkB=0))


# ---------------------------------------------------------------- S1
def fold(a, b):
    f = b / a
    return f"{f:,.0f}×" if f >= 20 else f"{f:.0f}×"


def dose_axis(fig, rect, doses, queries, ticklabels):
    ax = fig.add_axes(rect)
    n = len(queries); step = 1.0
    for x in doses: ax.axvline(x, color=GRID, lw=0.8, zorder=0)
    T = ax.get_yaxis_transform()
    for k, qi in enumerate(queries):
        y0 = (n - 1 - k) * step + 0.62
        q = doses[qi]; lo, hi = doses[qi - 1], doses[qi + 1]
        ax.plot([doses[0], doses[-1]], [y0, y0], color=LIGHT, lw=1.1, zorder=1)
        ax.plot(doses, [y0] * len(doses), "o", color=DOT, ms=3.4, zorder=2)
        ax.plot(q, y0, "D", color=INK, ms=6, zorder=4)
        for yy, a, b, c, ls in ((y0 - 0.25, lo, hi, TEAL, "-"), (y0 - 0.47, doses[0], doses[-1], BRN, (0, (4, 2.5)))):
            ax.plot([a, b], [yy, yy], color=c, lw=1.6, ls=ls, solid_capstyle="butt", zorder=3)
            for e in (a, b): ax.plot([e, e], [yy - 0.07, yy + 0.07], color=c, lw=1.6, zorder=3)
            ax.text(1.015, yy, fold(a, b), transform=T, fontsize=6.8, color=c, va="center", ha="left")
        ax.plot([q, q], [y0 - 0.55, y0], color=GUIDE, lw=0.6, ls=":", zorder=0)
        ax.text(-0.015, y0 - 0.22, f"Query {ticklabels[qi]} µM", transform=T, fontsize=7.5, color=INK, va="center", ha="right")
    ax.set_xscale("log"); ax.set_xlim(doses[0] / 1.35, doses[-1] * 1.35); ax.set_ylim(-0.05, n * step + 0.05)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks(doses); ax.set_xticklabels(ticklabels); ax.minorticks_off()
    ax.set_xlabel("Measured concentration (µM, log scale)")
    ax.text(1.015, n * step + 0.02, "Span", transform=T, fontsize=6.8, color=GREY, va="bottom", ha="left")
    return ax


def dose_geometry():
    fig = plt.figure(figsize=(FW, 6.1))
    sc = np.array([0.01, 0.1, 1, 10.0])
    u = np.array([0.00318, 0.01004, 0.03174, 0.10029, 0.31691, 1.00144, 3.16456, 10.0])
    title(fig, 0.985, "a", "Single-cell screen (GSM7056151): four doses, tenfold spacing")
    dose_axis(fig, [0.2, 0.735, 0.70, 0.17], sc, [1, 2], ["0.01", "0.1", "1", "10"])
    title(fig, 0.615, "b", "U2OS screen (GSE176150): eight doses, about 3.2-fold spacing")
    dose_axis(fig, [0.2, 0.085, 0.70, 0.475], u, [1, 2, 3, 4, 5, 6],
              ["0.0032", "0.010", "0.032", "0.10", "0.32", "1.0", "3.2", "10"])
    h = [Line2D([], [], marker="o", ls="", color=DOT, ms=3.6, label="Measured dose"),
         Line2D([], [], marker="D", ls="", color=INK, ms=5.5, label="Held-out query dose"),
         Line2D([], [], color=TEAL, lw=1.6, label="Nearer anchors"),
         Line2D([], [], color=BRN, lw=1.6, ls=(0, (4, 2.5)), label="Endpoint anchors")]
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.55, 0.955), ncol=4, fontsize=7,
               handletextpad=0.4, columnspacing=1.4, handlelength=2.2)
    save_rgb(fig, "FigureS1.png")


# ---------------------------------------------------------------- S2
def coverage():
    fig = plt.figure(figsize=(FW, 4.5))
    groups = [
        ("a", "Deposited treatment and vehicle groups", [("Monotherapy groups", 518, 528), ("Vehicle groups", 6, 6)]),
        ("b", "Planned and available comparisons", [("Rule × policy losses", 1500, 1584),
                                                     ("Paired policy contrasts", 738, 792), ("Vehicle comparisons", 261, 264)]),
        ("c", "Labels available for each comparison", [("Anchor policy, 0.1 µM", 123, 132), ("Anchor policy, 1 µM", 123, 132),
                                                        ("Drug matching, 0.1 µM", 118, 132), ("Drug matching, 1 µM", 119, 132)]),
    ]
    sub = {"c": ["Both policies and the vehicle", "", "All 48 comparisons and the target vehicle", ""]}
    tops = [0.915, 0.68, 0.375]; heights = [0.13, 0.20, 0.265]
    for (L, t, rows), top, hgt in zip(groups, tops, heights):
        title(fig, top + 0.045, L, t)
        ax = fig.add_axes([0.3, top - hgt, 0.5, hgt])
        n = len(rows)
        for i, (name, a, p) in enumerate(rows):
            ax.barh(i, 100 * a / p, height=0.55, color=TF, ec=TEAL, lw=0.8, zorder=2)
            if p > a: ax.barh(i, 100 * (p - a) / p, left=100 * a / p, height=0.55, color="white", ec=GREY, lw=0.6, hatch="////", zorder=2)
            ax.text(103, i, f"{a:,} / {p:,}", va="center", ha="left", fontsize=7.5, fontweight="bold", color=INK)
            ax.text(127, i, f"{100 * a / p:.1f}%", va="center", ha="left", fontsize=7, color=GREY)
        ax.set_ylim(n - 0.5, -0.5); ax.set_xlim(0, 100)
        ax.set_yticks(range(n)); ax.set_yticklabels([r[0] for r in rows], fontsize=7.5); ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.xaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_axisbelow(True)
        ax.set_xticks([0, 25, 50, 75, 100])
        if L == "c": ax.set_xlabel("Available (% of planned)")
        else: ax.set_xticklabels([])
        if L == "c":
            ax.axhline(1.5, color=LIGHT, lw=0.8)
    fig.legend(handles=[Patch(fc=TF, ec=TEAL, lw=0.8, label="Available"),
                        Patch(fc="white", ec=GREY, lw=0.6, hatch="////", label="Unavailable")],
               loc="upper right", bbox_to_anchor=(0.985, 0.995), ncol=2, fontsize=7, handlelength=1.6, columnspacing=1.2)
    save_rgb(fig, "FigureS2.png")


# ---------------------------------------------------------------- S3
def endpoints():
    fig, ax = canvas(5.0)
    cols = [
        (0.02, "a", "Single-cell screen: assigned-cell endpoint", "GSM7056151 · 58,347 features", [
            ("Normalize each assigned cell", "Positive-library cells; divide each by\nits sum over all 58,347 features"),
            ("Average cells within group", "Equal weight per cell within cell line,\nreplicate label, drug and dose"),
            ("Build fixed reference prediction", "Anchors from the same replicate label, or\nfrom the opposite label for drug matching"),
            ("Summarize query errors", "MSE over all features; labels\nweighted equally")],
         ("Two replicate labels per condition", "Their preparation history is unresolved")),
        (0.515, "b", "U2OS screen: bulk-well endpoint", "GSE176150 · 58,691 non-ERCC features", [
            ("Normalize each annotated well", "Positive-library wells; divide each by\nits sum over 58,691 non-ERCC features"),
            ("Average wells, then plates", "Per drug and dose: wells within plate,\nthen three plates per preparation"),
            ("Build fixed reference prediction", "Drug-matched or other-drug anchors\nfrom the same preparation"),
            ("Summarize query errors", "MSE over non-ERCC features; six queries\nper drug, then 14 drugs per preparation")],
         ("Three culture preparations", "Treated as independent, as reported by the source study")),
    ]
    W = 0.465
    for x, L, t, s, steps, unit in cols:
        fig.text(x, 0.985, L, fontsize=10, fontweight="bold", va="top", color=INK)
        fig.text(x + 0.035, 0.985, t, fontsize=8.5, fontweight="bold", va="top", color=INK)
        ax.text(x + 0.035, 0.94, s, fontsize=7, color=GREY, va="top")
        ys = [0.765, 0.59, 0.415, 0.24]; bh = 0.135
        for i, ((h, d), y) in enumerate(zip(steps, ys)):
            box(ax, x + 0.005, y, W, bh)
            badge(ax, x + 0.04, y + bh / 2, i + 1)
            ax.text(x + 0.07, y + bh * 0.74, h, fontsize=8, fontweight="bold", color=INK, va="center")
            ax.text(x + 0.07, y + bh * 0.33, d, fontsize=6.9, color=GREY, va="center", linespacing=1.3)
            if i < 3: arrow(ax, x + 0.005 + W / 2, y - 0.003, x + 0.005 + W / 2, ys[i + 1] + bh + 0.006)
        box(ax, x + 0.005, 0.03, W, 0.135, fc=PALE, ec=TEAL, lw=0.9)
        ax.text(x + 0.03, 0.135, "Independent unit", fontsize=6.8, color=TEAL, fontweight="bold", va="center")
        ax.text(x + 0.03, 0.098, unit[0], fontsize=8, fontweight="bold", color=INK, va="center")
        ax.text(x + 0.03, 0.065, unit[1], fontsize=6.9, color=GREY, va="center")
    save_rgb(fig, "FigureS3.png")


# ---------------------------------------------------------------- S4
def design():
    fig, ax = canvas(4.0)
    title(fig, 0.985, "a", "U2OS comparison: order of decisions")
    stages = [("Select study and rule", "Public U2OS screen;\nconcentration-linear\nrule as primary"),
              ("Specify protocol", "Same-preparation anchors,\ncomplete-panel rules,\npreparation sign test"),
              ("Acquire and evaluate", "Nine source plate files;\nfixed-reference\ncomparison"),
              ("Check arithmetic", "Selected losses and group\nmeans recomputed by a\nseparate implementation")]
    xs = [0.27, 0.465, 0.675, 0.875]; yl = 0.75
    ax.plot([xs[0], xs[-1]], [yl, yl], color=LIGHT, lw=2, zorder=1)
    for i, (x, (h, d)) in enumerate(zip(xs, stages)):
        badge(ax, x, yl, i + 1, color=TEAL if i < 2 else INK, rad=0.016)
        ax.text(x, yl + 0.06, h, ha="center", va="bottom", fontsize=8, fontweight="bold", color=INK)
        ax.text(x, yl - 0.05, d, ha="center", va="top", fontsize=6.9, color=GREY, linespacing=1.35)
    xm = (xs[1] + xs[2]) / 2
    ax.plot([xm, xm], [0.6, 0.9], color=BRN, lw=1.1, ls=(0, (3, 2)), zorder=0)
    ax.text(xm, 0.585, "Protocol fixed before U2OS\nexpression files were accessed", ha="center", va="top",
            fontsize=7, color=BRN, fontweight="bold", linespacing=1.3)
    box(ax, 0.02, yl - 0.06, 0.135, 0.12, fc=PALE, ec=LIGHT)
    ax.text(0.0875, yl, "Earlier\nsingle-cell\nresults", ha="center", fontsize=6.8, color=TEAL, va="center", linespacing=1.25)
    arrow(ax, 0.157, yl, xs[0] - 0.02, yl)
    # b
    title(fig, 0.43, "b", "Experimental and scoring units")
    box(ax, 0.33, 0.27, 0.34, 0.08, fc=PALE, ec=TEAL)
    ax.text(0.5, 0.31, "Exact sign test over three preparations", ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK)
    for k, x in enumerate([0.18, 0.5, 0.82]):
        arrow(ax, x, 0.19, 0.5 + (x - 0.5) * 0.35, 0.27, c=GUIDE)
        box(ax, x - 0.135, 0.03, 0.27, 0.16)
        ax.text(x, 0.155, f"Preparation {k + 1}", ha="center", va="center", fontsize=8, fontweight="bold", color=INK)
        ax.text(x, 0.11, "one nearer vs endpoint contrast", ha="center", va="center", fontsize=6.8, color=TEAL)
        ax.text(x, 0.065, "3 plates · 14 drugs · 6 queries", ha="center", va="center", fontsize=6.8, color=GREY)
    save_rgb(fig, "FigureS4.png")


def draw_schematics():
    dose_geometry(); coverage(); endpoints(); design()


if __name__ == "__main__":
    draw_schematics()
