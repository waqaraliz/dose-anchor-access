"""Supplementary Figures S5-S6 (S1-S4 are drawn by supplementary_schematics.py)."""
import csv
from common import *

mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"] = "standard"
FW = 7.09
DATA = HERE / "source_data" / "supplementary"
SH = {"1": "o", "2": "^", "3": "s"}       # preparation symbols, as in Fig. 2d


def tab(n):
    with next(DATA.glob(f"S{n:02}_*.csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def title(fig, y, letter, text, x=0.02):
    # letter and title share one baseline (cap height of the 10-pt letter below y)
    yb = y - 7.6 / (72 * fig.get_figheight())
    fig.text(x, yb, letter, fontsize=10, fontweight="bold", va="baseline", color=INK)
    fig.text(x + 0.035, yb, text, fontsize=8.5, fontweight="bold", va="baseline", color=INK)


def sign_counts():
    rows = tab(5)
    vals = [tuple(map(int, r["Nearest lower / higher"].split(" / "))) for r in rows]
    assert len(vals) == 6 and all(a + b == 123 for a, b in vals)
    red = [float(r["Mean reduction (%)"]) for r in rows]
    fig = plt.figure(figsize=(FW, 3.3))
    ax = fig.add_axes([0.25, 0.14, 0.56, 0.82])
    y = np.array([0, 1, 2, 3.6, 4.6, 5.6])
    for yi, (lo, hi), r in zip(y, vals, rows):
        ax.barh(yi, -lo, height=0.62, color=TF, ec=TEAL, lw=0.8, zorder=2)
        ax.barh(yi, hi, height=0.62, color=BF, ec=BRN, lw=0.8, zorder=2)
        ax.text(-lo - 2, yi, str(lo), ha="right", va="center", fontsize=7, fontweight="bold", color=TEAL)
        ax.text(hi + 2, yi, str(hi), ha="left", va="center", fontsize=7, fontweight="bold", color=BRN)
    ax.axvline(0, color=INK, lw=0.8, zorder=3)
    ax.set_xlim(-110, 110); ax.set_ylim(6.2, -1.2)
    ax.set_xticks([-100, -50, 0, 50, 100]); ax.set_xticklabels(["100", "50", "0", "50", "100"])
    ax.set_yticks(y); ax.set_yticklabels([RFULL["_".join(r["Affine rule"].lower().split())] for r in rows])
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    ax.xaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_axisbelow(True)
    ax.set_xlabel("Number of labels (of 123)")
    T = ax.get_yaxis_transform()
    for yy, d in ((-0.75, "Query 0.1 µM"), (2.85, "Query 1 µM")):
        ax.text(-0.42, yy, d, transform=T, fontsize=8, fontweight="bold", color=INK, va="center")
    ax.text(-55, -0.85, "Lower error with nearer anchors", fontsize=7, color=TEAL, ha="center", va="center")
    ax.text(55, -0.85, "Higher error with nearer anchors", fontsize=7, color=BRN, ha="center", va="center")
    ax.text(1.06, -0.85, "Change in\nmean MSE", transform=T, fontsize=7, color=GREY, ha="left", va="center", linespacing=1.2)
    for yi, rr in zip(y, red):
        ax.text(1.06, yi, f"−{rr:.1f}%" if rr > 0 else f"+{-rr:.1f}%", transform=T, fontsize=7.5,
                fontweight="bold", color=TEAL if rr > 0 else BRN, ha="left", va="center")
    save_rgb(fig, "FigureS5.png")


def auxiliary():
    rows = tab(11)
    lk = {(r["Batch"], r["Rule"].split(" (")[0], r["Anchor reference"]): float(r["Nearest / endpoint"]) for r in rows}
    assert len(lk) == 18
    rules = ["Concentration linear", "Anchor mean", "Log linear"]
    names = ["Concentration-linear\n(primary)", "Anchor mean", "Log-linear"]
    fig = plt.figure(figsize=(FW, 3.0))
    for k, (ref, ttl) in enumerate([("drug matched", "Drug-matched anchors"), ("other drug mean", "Other-drug anchors (pooled)")]):
        x0 = 0.2 + k * 0.41
        title(fig, 0.985, "ab"[k], ttl, x=x0 - 0.18 if k == 0 else x0 - 0.03)
        ax = fig.add_axes([x0, 0.16, 0.35, 0.64])
        for i, r in enumerate(rules):
            v = np.array([lk[b, r, ref] for b in "123"]); g = float(np.exp(np.log(v).mean()))
            ax.barh(i, abs(1 - g), left=min(g, 1), height=0.6, color=TF if g < 1 else BF, ec=TEAL if g < 1 else BRN, lw=0.8, zorder=2)
            for b, vv in zip("123", v):
                ax.plot(vv, i, SH[b], ms=4.2, color=INK if vv < 1 else "white", mec=INK, mew=0.7, zorder=3)
            lo, hi = min(g, v.min()), max(g, v.max())
            fmt = f"{g:.2f}" if k == 0 else f"{g:.3f}"
            if g < 1: ax.text(lo / (1.06 if k == 0 else 1.004), i, fmt, ha="right", va="center", fontsize=7, fontweight="bold", color=TEAL)
            else: ax.text(hi * 1.004, i, fmt, ha="left", va="center", fontsize=7, fontweight="bold", color=BRN)
        ax.axvline(1, color=REF, lw=0.9, ls="--", zorder=1)
        ax.set_xscale("log"); ax.minorticks_off()
        if k == 0: ax.set_xlim(0.2, 1.3); ax.set_xticks([0.25, 0.5, 1]); ax.set_xticklabels(["0.25", "0.5", "1"])
        else: ax.set_xlim(0.96, 1.06); ax.set_xticks([0.97, 1, 1.03]); ax.set_xticklabels(["0.97", "1", "1.03"])
        ax.set_ylim(2.6, -0.6); ax.set_yticks(range(3)); ax.set_yticklabels(names if k == 0 else [""] * 3)
        ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
        ax.xaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_axisbelow(True)
        ax.set_xlabel("Mean MSE ratio, nearer/endpoint (log scale)", fontsize=7.5)
    fig.legend(handles=[Patch(fc=TF, ec=TEAL, lw=0.8, label="Lower with nearer anchors"),
                        Patch(fc=BF, ec=BRN, lw=0.8, label="Higher with nearer anchors")] +
                       [Line2D([], [], marker=SH[b], ls="", color=INK, ms=4, label=f"Preparation {b}") for b in "123"],
               loc="upper center", bbox_to_anchor=(0.55, 0.925), ncol=5, fontsize=7, handlelength=1.5, columnspacing=1.2, handletextpad=0.4)
    save_rgb(fig, "FigureS6.png")


if __name__ == "__main__":
    from supplementary_schematics import draw_schematics
    draw_schematics()   # Supplementary Figs S1-S4
    sign_counts()       # Supplementary Fig. S5
    auxiliary()         # Supplementary Fig. S6
