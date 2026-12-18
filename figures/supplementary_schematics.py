"""Supplementary Figures S1-S4 (dose pairs, data coverage, endpoints, U2OS design)."""
from common import *
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle

mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"] = "standard"
FW = 7.09
DOT = "#5B666B"                    # measured-dose markers, as in Fig. 2a
PALE = "#EEF6F4"                   # pale teal panel fill


def canvas(h):
    fig = plt.figure(figsize=(FW, h))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    return fig, ax


def title(fig, y, letter, text, x=0.02):
    # letter and title share one baseline (cap height of the 10-pt letter below y)
    yb = y - 7.6 / (72 * fig.get_figheight())
    fig.text(x, yb, letter, fontsize=10, fontweight="bold", va="baseline", color=INK)
    fig.text(x + 0.035, yb, text, fontsize=8.5, fontweight="bold", va="baseline", color=INK)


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
            ax.text(137, i, f"{100 * a / p:.1f}%", va="center", ha="right", fontsize=7, color=GREY)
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


# ---------------------------------------------------------------- icons
PROF = [0.55, 0.9, 0.4, 0.75, 1.0, 0.5, 0.8]


def profile(ax, x, y, w, h, hs=PROF, color=INK, ec=None, lw=0):
    n = len(hs); bw = w / n
    for i, v in enumerate(hs):
        ax.add_patch(Rectangle((x + i * bw + bw * 0.12, y), bw * 0.76, h * v, fc=color, ec=ec or color, lw=lw, zorder=3))


def plate(ax, x, y, w, h, rows=4, cols=6, fill=TF, ec=TEAL, z=3):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.004", fc="white", ec=GREY, lw=0.6, zorder=z))
    for r in range(rows):
        for c in range(cols):
            ax.add_patch(Rectangle((x + w * (0.08 + 0.84 * c / cols), y + h * (0.1 + 0.8 * r / rows)), w * 0.84 / cols * 0.7, h * 0.8 / rows * 0.7,
                                   fc=fill, ec="none", zorder=z + 0.5))


def mini_anchor(ax, x0, x1, yc, dy):
    xs = np.linspace(x0, x1, 6); q = 2
    ax.plot([x0, x1], [yc, yc], color=LIGHT, lw=1.0, zorder=2)
    for i, x in enumerate(xs):
        if i == q: ax.plot(x, yc, "o", ms=3.6, mfc="white", mec=INK, mew=0.9, zorder=4)
        else: ax.plot(x, yc, "o", ms=3.2, color=INK, zorder=4)
    ax.plot([xs[1], xs[1], xs[3], xs[3]], [yc + dy * 0.45, yc + dy, yc + dy, yc + dy * 0.45], color=TEAL, lw=1.2, zorder=3)
    ax.plot([xs[0], xs[0], xs[-1], xs[-1]], [yc - dy * 0.45, yc - dy, yc - dy, yc - dy * 0.45], color=BRN, lw=1.1, ls=(0, (2.5, 1.5)), zorder=3)


def small_arrow(ax, x0, x1, y):
    arrow(ax, x0, y, x1, y, c=GUIDE, lw=0.9)


def step_icon(ax, kind, x0, x1, yc, hh):
    w = x1 - x0; lab = dict(ha="center", va="top", fontsize=5.4, color=GREY)
    def right(scale=0.85):
        profile(ax, x0 + w * 0.70, yc - hh / 2, w * 0.30, hh * scale, PROF, color=INK)
    if kind in ("norm", "avg_cells", "avg_wells"):
        small_arrow(ax, x0 + w * 0.40, x0 + w * 0.60, yc + hh * 0.05)
    if kind == "norm":
        profile(ax, x0, yc - hh / 2, w * 0.30, hh, [0.3, 1.0, 0.55, 0.8, 0.4, 0.95, 0.6], color=GREY)
        ax.text(x0 + w * 0.5, yc - hh * 0.12, "÷ sum", **lab)
        profile(ax, x0 + w * 0.70, yc - hh / 2, w * 0.30, hh * 0.62, [0.3, 1.0, 0.55, 0.8, 0.4, 0.95, 0.6], color=INK)
    elif kind == "avg_cells":
        for k, off in enumerate((0.0, 0.05, 0.10)):
            hs = np.clip(np.array(PROF) + np.array([0.2, -0.3, 0.3, -0.2, 0.0, 0.3, -0.3][::(1 if k % 2 else -1)]) * (0.5 + 0.3 * k), 0.15, 1.1)
            profile(ax, x0 + w * off * 0.6, yc - hh / 2 + hh * off * 1.2, w * 0.28, hh * 0.62, hs, color=LIGHT, ec=GREY, lw=0.3)
        ax.text(x0 + w * 0.5, yc - hh * 0.12, "mean", **lab); right()
    elif kind == "avg_wells":
        plate(ax, x0, yc - hh * 0.42, w * 0.32, hh * 0.84)
        ax.text(x0 + w * 0.5, yc - hh * 0.12, "mean", **lab); right()
    elif kind == "anchor":
        mini_anchor(ax, x0 + w * 0.04, x1 - w * 0.04, yc, hh * 0.42)
    elif kind == "mse":
        profile(ax, x0, yc - hh / 2, w * 0.30, hh * 0.85, [0.5, 0.8, 0.45, 0.7, 0.95, 0.55, 0.75], color=TEAL)
        ax.text(x0 + w * 0.5, yc + hh * 0.12, "vs", ha="center", va="center", fontsize=6.0, color=GREY)
        ax.text(x0 + w * 0.5, yc - hh * 0.5, "MSE", ha="center", va="bottom", fontsize=5.8, fontweight="bold", color=INK)
        right()


# ---------------------------------------------------------------- S3
def endpoints():
    fig, ax = canvas(5.2)
    cols = [
        (0.02, "a", "Single-cell screen: assigned-cell endpoint", "GSM7056151 · 58,347 features", [
            ("Normalize each assigned cell", "Positive-library cells; each divided\nby its sum over all 58,347 features", "norm"),
            ("Average cells within group", "Equal weight per cell within cell\nline, replicate label, drug and dose", "avg_cells"),
            ("Build fixed reference prediction", "Anchors from the same replicate label,\nor the opposite label for drug matching", "anchor"),
            ("Summarize query errors", "MSE over all features;\nlabels weighted equally", "mse")],
         ("Two replicate labels per condition", "Their preparation history is unresolved", "labels")),
        (0.515, "b", "U2OS screen: bulk-well endpoint", "GSE176150 · 58,691 non-ERCC features", [
            ("Normalize each annotated well", "Positive-library wells; each divided\nby its sum over 58,691 features", "norm"),
            ("Average wells, then plates", "Per drug and dose: wells within\nplate, then three plates", "avg_wells"),
            ("Build fixed reference prediction", "Drug-matched or other-drug\nanchors from the same preparation", "anchor"),
            ("Summarize query errors", "Six queries per drug, then\n14 drugs per preparation", "mse")],
         ("Three culture preparations", "Treated as independent, as in the source study", "preps")),
    ]
    W = 0.465
    for x, L, t, s, steps, unit in cols:
        title(fig, 0.985, L, t, x=x)
        ax.text(x + 0.035, 0.925, s, fontsize=7, color=GREY, va="center")
        shades = ["#ECEFEF", "#C9CFD0", "#9AA3A6", "#6B767A", "#3D484D"]
        if L == "a":   # vehicle + four doses, tenfold steps (as in Fig. 1a)
            from matplotlib.patches import Ellipse
            for j, c in enumerate(shades):
                ax.add_patch(Ellipse((x + 0.302 + j * 0.03, 0.925), 0.024, 0.024 * FW / 5.2 * 0.75, fc=c, ec=GREY, lw=0.5, zorder=3))
            ax.text(x + 0.47, 0.925, "dose", fontsize=6, color=GREY, va="center", ha="right")
        else:          # vehicle + eight doses, ~3.2-fold steps
            cm = mpl.colors.LinearSegmentedColormap.from_list("g", [shades[0], shades[-1]])
            for j in range(9):
                ax.add_patch(Rectangle((x + 0.302 + j * 0.0145, 0.912), 0.012, 0.026, fc=cm(j / 8), ec=GREY, lw=0.4, zorder=3))
            ax.text(x + 0.47, 0.925, "dose", fontsize=6, color=GREY, va="center", ha="right")
        ys = [0.745, 0.57, 0.395, 0.22]; bh = 0.135
        for i, ((h, d, kind), y) in enumerate(zip(steps, ys)):
            box(ax, x + 0.005, y, W, bh)
            badge(ax, x + 0.04, y + bh / 2, i + 1)
            ax.text(x + 0.07, y + bh * 0.74, h, fontsize=8, fontweight="bold", color=INK, va="center")
            ax.text(x + 0.07, y + bh * 0.33, d, fontsize=6.9, color=GREY, va="center", linespacing=1.3)
            ax.plot([x + 0.335, x + 0.335], [y + bh * 0.15, y + bh * 0.85], color=LIGHT, lw=0.7, zorder=2)
            step_icon(ax, kind, x + 0.352, x + 0.455, y + bh * 0.5, bh * 0.5)
            if i < 3: arrow(ax, x + 0.005 + W / 2, y - 0.003, x + 0.005 + W / 2, ys[i + 1] + bh + 0.006)
        box(ax, x + 0.005, 0.03, W, 0.135, fc=PALE, ec=TEAL, lw=0.9)
        ax.text(x + 0.03, 0.135, "Independent unit", fontsize=6.8, color=TEAL, fontweight="bold", va="center")
        ax.text(x + 0.03, 0.098, unit[0], fontsize=8, fontweight="bold", color=INK, va="center")
        ax.text(x + 0.03, 0.065, unit[1], fontsize=6.9, color=GREY, va="center")
        if unit[2] == "labels":
            for k, yy in enumerate((0.115, 0.06)):
                ax.add_patch(FancyBboxPatch((x + 0.37, yy - 0.017), 0.075, 0.034, boxstyle="round,pad=0,rounding_size=0.012",
                                            mutation_aspect=FW / 5.2, fc="white", ec=TEAL, lw=0.8, zorder=3))
                ax.text(x + 0.4075, yy, f"label {k + 1}", ha="center", va="center", fontsize=6.2, color=TEAL, zorder=4)
        else:
            for k, (mk, xx) in enumerate(zip("o^s", (0.365, 0.397, 0.429))):
                plate(ax, x + xx, 0.07, 0.026, 0.05, rows=3, cols=4)
                ax.plot(x + xx + 0.013, 0.05, mk, ms=3.4, color=INK, zorder=4)
    save_rgb(fig, "FigureS3.png")


# ---------------------------------------------------------------- S4
def stage_icon(ax, kind, x, y, asp):
    from matplotlib.patches import Ellipse
    if kind == "select":      # magnifier over a dose series
        ax.plot([x - 0.034, x + 0.022], [y - 0.006, y - 0.006], color=LIGHT, lw=1.0, zorder=2)
        for j in range(5):
            ax.plot(x - 0.034 + j * 0.014, y - 0.006, "o", ms=2.4, color=INK, zorder=3)
        ax.add_patch(Ellipse((x + 0.003, y + 0.002), 0.022, 0.022 * asp, fc="white", ec=TEAL, lw=1.2, zorder=4, alpha=0.85))
        ax.plot([x + 0.003, x - 0.011, x + 0.017], [y + 0.002, y + 0.002, y + 0.002], alpha=0)
        ax.plot([x + 0.011, x + 0.022], [y + 0.002 - 0.008 * asp, y + 0.002 - 0.018 * asp], color=TEAL, lw=1.7, solid_capstyle="round", zorder=4)
    elif kind == "protocol":  # document with checked items
        ax.add_patch(FancyBboxPatch((x - 0.018, y - 0.028 * asp / 2.4), 0.036, 0.06 * asp / 2.4, boxstyle="round,pad=0,rounding_size=0.003",
                                    fc="white", ec=GREY, lw=0.7, zorder=3))
        for j in range(3):
            yy = y + (0.018 - j * 0.018) * asp / 2.4
            ax.plot([x - 0.012, x - 0.007, x - 0.002], [yy, yy - 0.004 * asp / 2.4, yy + 0.006 * asp / 2.4], color=TEAL, lw=0.9, zorder=4)
            ax.plot([x + 0.002, x + 0.013], [yy, yy], color=GREY, lw=0.8, zorder=4)
    elif kind == "acquire":   # plate files
        for j in (2, 1, 0):
            plate(ax, x - 0.036 + j * 0.012, y - 0.024 + j * 0.012, 0.046, 0.036, rows=3, cols=6, z=3 + (2 - j))
    elif kind == "check":     # two implementations agree
        for dx_ in (-0.034, 0.010):
            ax.add_patch(FancyBboxPatch((x + dx_, y - 0.02), 0.024, 0.045, boxstyle="round,pad=0,rounding_size=0.003", fc="white", ec=GREY, lw=0.7, zorder=3))
            for j in range(3):
                ax.plot([x + dx_ + 0.005, x + dx_ + 0.005 + (0.014 if j != 1 else 0.009)], [y + 0.012 - j * 0.011] * 2, color=INK, lw=0.8, zorder=4)
        ax.text(x, y + 0.002, "=", ha="center", va="center", fontsize=8, fontweight="bold", color=TEAL, zorder=4)


def design():
    H = 4.8; asp = FW / H
    fig, ax = canvas(H)
    title(fig, 0.985, "a", "U2OS comparison: order of decisions")
    stages = [("Select study and rule", "Public U2OS screen;\nconcentration-linear\nrule as primary", "select"),
              ("Specify protocol", "Same-preparation anchors,\ncomplete-panel rules,\npreparation sign test", "protocol"),
              ("Acquire and evaluate", "Nine source plate files;\nfixed-reference\ncomparison", "acquire"),
              ("Check arithmetic", "Selected losses and group\nmeans recomputed by a\nseparate implementation", "check")]
    xs = [0.27, 0.465, 0.675, 0.875]; yl = 0.705
    xm = (xs[1] + xs[2]) / 2
    box(ax, 0.185, 0.555, xm - 0.19, 0.375, fc=PALE, ec="none")
    box(ax, xm + 0.005, 0.555, 0.975 - xm, 0.375, fc="#F4F5F5", ec="none")
    ax.text(0.2, 0.905, "Before U2OS expression data were opened", fontsize=6.6, color=TEAL, fontweight="bold", va="center")
    ax.text(xm + 0.02, 0.905, "After data access", fontsize=6.6, color=GREY, fontweight="bold", va="center")
    ax.plot([xs[0], xs[-1]], [yl, yl], color=LIGHT, lw=2, zorder=1)
    for i, (x, (h, d, kind)) in enumerate(zip(xs, stages)):
        stage_icon(ax, kind, x, 0.835, asp)
        badge(ax, x, yl, i + 1, color=TEAL if i < 2 else INK, rad=0.016)
        ax.text(x, yl + 0.05, h, ha="center", va="bottom", fontsize=8, fontweight="bold", color=INK)
        ax.text(x, yl - 0.045, d, ha="center", va="top", fontsize=6.9, color=GREY, linespacing=1.35)
    ax.plot([xm, xm], [0.5, 0.95], color=BRN, lw=1.1, ls=(0, (3, 2)), zorder=2)
    ax.text(xm, 0.49, "Protocol fixed before U2OS\nexpression files were accessed", ha="center", va="top",
            fontsize=7, color=BRN, fontweight="bold", linespacing=1.3)
    box(ax, 0.02, yl - 0.055, 0.135, 0.11, fc=PALE, ec=LIGHT)
    ax.text(0.0875, yl, "Earlier\nsingle-cell\nresults", ha="center", fontsize=6.8, color=TEAL, va="center", linespacing=1.25)
    arrow(ax, 0.157, yl, xs[0] - 0.02, yl)
    # b
    title(fig, 0.385, "b", "Experimental and scoring units")
    box(ax, 0.3, 0.235, 0.4, 0.075, fc=PALE, ec=TEAL)
    ax.text(0.5, 0.2725, "Exact sign test over three preparation contrasts", ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK)
    for k, (x, mk) in enumerate(zip([0.18, 0.5, 0.82], "o^s")):
        arrow(ax, x, 0.17, 0.5 + (x - 0.5) * 0.4, 0.235, c=GUIDE)
        box(ax, x - 0.15, 0.02, 0.3, 0.15)
        ax.plot(x - 0.115, 0.14, mk, ms=4.6, color=INK, zorder=4)
        ax.text(x - 0.095, 0.14, f"Preparation {k + 1}", ha="left", va="center", fontsize=8, fontweight="bold", color=INK)
        ax.text(x - 0.13, 0.097, "nearer vs endpoint\ncontrast", ha="left", va="center", fontsize=6.6, color=TEAL, linespacing=1.2)
        ax.text(x - 0.13, 0.045, "14 drugs · 6 queries", ha="left", va="center", fontsize=6.6, color=GREY)
        for j in range(3):
            plate(ax, x + 0.012 + j * 0.044, 0.065, 0.038, 0.062, rows=4, cols=6)
        ax.text(x + 0.078, 0.042, "3 plates", ha="center", va="center", fontsize=6.2, color=GREY)
    save_rgb(fig, "FigureS4.png")


def draw_schematics():
    dose_geometry(); coverage(); endpoints(); design()


if __name__ == "__main__":
    draw_schematics()
