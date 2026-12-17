"""Figure 7. Learned dose-response models under the anchor-access contrast.

Reads the result tables written by analyses/learned_models.py and the panel
tables derived from them. Run from the figures/ directory of the repository:
    python figure7.py
"""
from common import *   # noqa: F401,F403  (style, palette, save_rgb, source paths)
import numpy as np, pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator, FixedLocator, FixedFormatter
import matplotlib as mpl, matplotlib.pyplot as plt

S = W / "learned_models"
PA = pd.read_csv(S / "panelA_u2os_means.csv")
R = pd.read_csv(S / "u2os_ranking_ratios.csv")
A = pd.read_csv(S / "u2os_access_ratios.csv")
SA = pd.read_csv(S / "sc_access_ratios.csv")
SA["red"] = 100 * (1 - SA.est)
SA["lo"] = 100 * (1 - SA.drug_hi); SA["hi"] = 100 * (1 - SA.drug_lo)
SA["tlo"] = 100 * (1 - SA.twoway_hi); SA["thi"] = 100 * (1 - SA.twoway_lo)
M = PA.pivot_table(index=["prep", "policy"], columns="predictor", values="mse") * 1e9

FAINT = "#C3D0CE"   # unhighlighted rank connectors
ORD = ["model1", "model2", "concentration_linear"]
NAME = {"model1": "Model 1", "model2": "Model 2", "concentration_linear": "Reference"}
SH = {"model1": "M1", "model2": "M2", "concentration_linear": "Ref"}
HATCH = {"model1": None, "model2": "////", "concentration_linear": "...."}

mpl.rc_file_defaults(); apply_figure_style()
mpl.rcParams["savefig.bbox"] = "standard"
mpl.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": FONT,
                     "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold"})

# Figure 7.
# 1. U2OS (GSE176150) preparation means and single-cell (GSM7056151) group means; drug-matched
#    anchors; units and equal-weight averaging as in the primary analyses.
# 2. Model 1: latent cross-drug dose-response model (per-drug sigmoid dose scaler x shared decoder
#    x drug embedding, 50 PCA components, mean of 5 seeds). Model 2: shared-sigmoid model with the
#    slope taken from the other drugs. Each was trained on all other drugs plus the target drug at
#    two doses, the nearer anchors or the endpoint anchors; the query profile was never used.
# 3. a: order of the three predictors by mean MSE under each access policy, one column pair per
#    preparation; rank 1 is the lowest error.
# 4. b: mean MSE with nearer access divided by mean MSE with endpoint access, for each predictor in
#    each preparation; whiskers are 95% intervals from 10,000 resamples of the 14 drugs within that
#    preparation.
# 5. c: each model's mean MSE divided by the reference's mean MSE under the same policy, bars drawn
#    from the equal-error line on a log scale (dots = each preparation).
# 6. d: single-cell reduction in mean MSE with nearer access, 100 x (1 - nearer/endpoint); thick
#    lines = 95% intervals from resampling drugs, thin lines also resample cell lines; filled dots
#    mark intervals excluding zero.
FH = 5.3; _k = 5.6 / FH   # layout drafted at 5.6 in tall; _y keeps distances from the top edge
_y = lambda y: 1 - (1 - y) * _k
fig = plt.figure(figsize=(7.09, FH))
TOP = (_y(0.605), 0.268 * _k)   # (bottom, height) of the upper row
BOT = (_y(0.165), 0.29 * _k)    # (bottom, height) of the lower row
LH = _y(0.51)                   # heading line of the lower row


def head(x, y, letter, text):
    fig.text(x, y, letter, fontsize=10, fontweight="bold", va="top", color=INK)
    fig.text(x + 0.035, y, text, fontsize=8.5, fontweight="bold", va="top", color=INK)


def grid(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0); ax.set_axisbelow(True)


def openframe(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(True)


# ---- a: rank reversal
head(0.01, _y(0.985), "a", "Anchor access reversed the predictor ranking")
fig.text(0.105, _y(0.944), "M1, latent cross-drug model;  M2, shared-sigmoid model;\n"
         "Ref, concentration-linear interpolation", fontsize=6.3, color=GREY, va="top",
         linespacing=1.45)
ax = fig.add_axes([0.105, TOP[0], 0.40, TOP[1]])
for gi, p in enumerate((1, 2, 3)):
    c = gi * 1.0; xe, xn = c - 0.26, c + 0.26
    rk = {pol: {k: i + 1 for i, k in enumerate(sorted(ORD, key=lambda z: M.loc[(p, pol), z]))}
          for pol in ("endpoint", "nearer")}
    for k in ORD:
        hot = k == "model1"
        ax.plot([xe, xn], [rk["endpoint"][k], rk["nearer"][k]], color=INK if hot else FAINT,
                lw=1.9 if hot else 1.5, zorder=3 if hot else 2, solid_capstyle="round")
    for k in ORD:
        for xx, rr, fc, ec in ((xe, rk["endpoint"][k], BF, BRN), (xn, rk["nearer"][k], TF, TEAL)):
            ax.scatter([xx], [rr], s=150, color=fc, edgecolor=ec, lw=0.9, zorder=4)
            ax.text(xx, rr, SH[k], ha="center", va="center", fontsize=5.8, color=INK, zorder=5,
                    fontweight="bold" if k == "model1" else "normal")
    ax.text(xe, 0.47, "Endpoint", ha="center", va="center", fontsize=6.5, color=BRN)
    ax.text(xn, 0.47, "Nearer", ha="center", va="center", fontsize=6.5, color=TEAL)
    ax.text(c, 3.60, f"Preparation {p}", ha="center", va="top", fontsize=6.6, color=INK)
ax.set_xlim(-0.5, 2.5); ax.set_ylim(3.5, 0.25)
ax.set_yticks([1, 2, 3]); ax.set_yticklabels(["1st", "2nd", "3rd"], fontsize=7)
ax.set_ylabel("Rank by mean error"); ax.set_xticks([]); ax.tick_params(axis="x", length=0)
openframe(ax); grid(ax)

# ---- b: access effect as a ratio, per preparation
head(0.535, _y(0.985), "b", "Nearer access cut error in all nine comparisons")
bx = fig.add_axes([0.625, TOP[0], 0.35, TOP[1]]); bw = 0.26
for gi, p in enumerate((1, 2, 3)):
    for j, k in enumerate(ORD):
        d = A[(A.model == k) & (A.unit == f"prep{p}")].iloc[0]; x = gi + (j - 1) * bw
        bx.bar(x, d.est, width=bw * 0.84, color=TF, edgecolor=TEAL, lw=0.8, hatch=HATCH[k],
               zorder=2)
        bx.errorbar(x, d.est, yerr=[[d.est - d.lo], [d.hi - d.est]], fmt="none", ecolor=INK,
                    elinewidth=0.7, capsize=1.5, zorder=3)
        bx.text(x, d.hi + 0.025, f"{d.est:.2f}", ha="center", va="bottom", fontsize=5.8,
                fontweight="bold", color=INK)
bx.axhline(1, color=REF, lw=0.8, ls="--", zorder=1)
bx.set_xticks([0, 1, 2])
bx.set_xticklabels(["Preparation 1", "Preparation 2", "Preparation 3"], fontsize=6.6)
bx.tick_params(axis="x", length=0); bx.set_xlim(-0.6, 2.6); bx.set_ylim(0, 1.22)
bx.set_ylabel("Nearer / endpoint MSE ratio"); grid(bx); openframe(bx)
bx.legend(handles=[Patch(fc=TF, ec=TEAL, lw=0.8, hatch=HATCH[k], label=NAME[k]) for k in ORD],
          loc="upper center", bbox_to_anchor=(0.5, 1.03), ncol=3, fontsize=6.3, frameon=False,
          handlelength=1.3, handleheight=0.9, columnspacing=0.9)

# ---- c: ranking against the reference
head(0.01, LH, "c", "Both models crossed the reference")
cx = fig.add_axes([0.105, BOT[0], 0.40, BOT[1]]); cw = 0.34
for i, m in enumerate(("model1", "model2")):
    for j, (pol, fc, ec) in enumerate((("endpoint", BF, BRN), ("nearer", TF, TEAL))):
        d = (R[(R.model == m) & (R.reference == "concentration_linear") & (R.policy == pol)]
             .set_index("unit").loc[["prep1", "prep2", "prep3"]])
        x = i + (j - 0.5) * cw; v = d.est.mean()
        cx.bar(x, v - 1, bottom=1, width=cw * 0.92, color=fc, edgecolor=ec, lw=0.8, zorder=2)
        cx.scatter(x + 0.085 + np.array([-0.04, 0, 0.04]), d.est.values, s=7, color=INK,
                   zorder=4, lw=0)
        cx.text(x - 0.075, v * 1.016 if v >= 1 else v * 0.984, f"{v:.2f}", ha="center",
                va="bottom" if v >= 1 else "top", fontsize=6.4, fontweight="bold", color=INK)
cx.axhline(1, color=REF, lw=0.8, ls="--", zorder=1)
cx.set_yscale("log"); cx.yaxis.set_minor_locator(NullLocator())
cx.yaxis.set_major_locator(FixedLocator([0.7, 0.85, 1, 1.2, 1.4]))
cx.yaxis.set_major_formatter(FixedFormatter(["0.7", "0.85", "1", "1.2", "1.4"]))
cx.set_ylim(0.64, 1.62); cx.set_xticks([0, 1])
cx.set_xticklabels(["Model 1", "Model 2"], fontsize=6.8); cx.tick_params(axis="x", length=0)
cx.set_xlim(-0.6, 1.6); cx.set_ylabel("Model MSE / reference MSE"); grid(cx); openframe(cx)
cx.text(1.58, 0.655, "Model lower error", fontsize=6.2, color=GREY, ha="right", va="bottom")
cx.legend(handles=[Patch(fc=BF, ec=BRN, lw=0.8, label="Endpoint access"),
                   Patch(fc=TF, ec=TEAL, lw=0.8, label="Nearer access"),
                   Line2D([], [], ls="none", marker="o", ms=2.6, color=INK, label="Each preparation")],
          loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=3, fontsize=6.3, frameon=False,
          handlelength=1.3, columnspacing=1.2)

# ---- d: single-cell screen
head(0.535, LH, "d", "Single-cell: same direction, wider intervals")
dx = fig.add_axes([0.625, BOT[0], 0.35, BOT[1]])
xpos, labs = [], []
for gi, q in enumerate((0.1, 1.0)):
    for k, key in enumerate(ORD):
        d = SA[(SA.model == key) & (SA["query"] == q)].iloc[0]
        x = gi * 3.6 + k; xpos.append(x); labs.append(NAME[key])
        dx.bar(x, d.red, width=0.72, color=TF, edgecolor=TEAL, lw=0.8, hatch=HATCH[key], zorder=2)
        dx.plot([x, x], [d.tlo, d.thi], color=INK, lw=0.6, zorder=3)
        dx.plot([x, x], [d.lo, d.hi], color=INK, lw=1.7, zorder=4)
        dx.scatter([x], [d.red], s=12, zorder=5, color=INK if d.lo > 0 else "white",
                   edgecolor=INK, lw=0.7)
        dx.text(x, d.thi + 3, f"{d.red:.0f}", ha="center", va="bottom", fontsize=6.2,
                fontweight="bold", color=INK)
dx.axhline(0, color=REF, lw=0.8, ls="--", zorder=1)
dx.set_xticks(xpos)
dx.set_xticklabels(labs, fontsize=6.2, rotation=40, ha="right", rotation_mode="anchor")
dx.tick_params(axis="x", length=0); dx.set_xlim(-0.75, xpos[-1] + 0.75)
dx.set_ylim(-58, 114); dx.set_yticks([-50, -25, 0, 25, 50, 75, 100])
dx.set_ylabel("Reduction in mean MSE (%)"); grid(dx); openframe(dx)
for s0, t in ((1, "Single-cell, 0.1 µM"), (4.6, "Single-cell, 1 µM")):
    dx.text(s0, 107, t, ha="center", va="center",
            fontsize=6.8, fontweight="bold", color=INK)
dx.legend(handles=[Line2D([], [], color=INK, lw=1.7, label="95% CI, drugs"),
                   Line2D([], [], color=INK, lw=0.6, label="95% CI, cell lines × drugs")],
          loc="lower left", fontsize=6.2, frameon=False, handlelength=1.5, labelspacing=0.35,
          borderaxespad=0.25)
save_rgb(fig, "Figure7.png")
