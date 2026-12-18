"""Supplementary Figures S7-S13: results stated in the text, drawn from the deposited data.

Reads figures/source_data/ and the processed data archive (DOSE_ANCHOR_DATA, as for the analyses).
"""
import json, os, pathlib
from common import *
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"] = "standard"
FW = 7.09
DATA = pathlib.Path(os.environ.get("DOSE_ANCHOR_DATA", HERE.parent / "data"))
ANALYSES = HERE.parent / "analyses"
SH = {1: "o", 2: "^", 3: "s"}
CLS = ["A172", "T98G", "U87MG"]; CLM = dict(zip(CLS, ["o", "^", "s"]))
RS = {"am": "anchor_mean", "cl": "concentration_linear", "ll": "log_linear"}
RLAB = {"anchor_mean": "Anchor mean", "concentration_linear": "Concentration-linear", "log_linear": "Log-linear"}
DIV = LinearSegmentedColormap.from_list("nearend", [TEAL, TF, "#FFFFFF", BF, BRN])
DOSES = [0.00318, 0.01004, 0.03174, 0.10029, 0.31691, 1.00144, 3.16456, 10.0]
QLAB = ["0.010", "0.032", "0.10", "0.32", "1.0", "3.2"]


def title(fig, y, letter, text, x=0.02):
    # letter and title share one baseline (cap height of the 10-pt letter below y)
    yb = y - 7.6 / (72 * fig.get_figheight())
    fig.text(x, yb, letter, fontsize=10, fontweight="bold", va="baseline", color=INK)
    fig.text(x + 0.035, yb, text, fontsize=8.5, fontweight="bold", va="baseline", color=INK)


def clean(ax, grid="x"):
    if grid: getattr(ax, grid + "axis").grid(True, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)


def u2os_losses():
    L = pd.read_csv(DATA / "u2os" / "LOSSES.csv")
    L = L[L.reference == "drug_matched"].copy()
    L["policy"] = L.policy.map({"nearest": "n", "endpoints": "e"})
    meta = pd.read_csv(HERE.parent / "u2os" / "sources" / "drugseq2022_meta.csv")
    name = dict(zip(meta.treatment, meta.compound))
    L["treatment"] = L.treatment.map(name); assert L.treatment.notna().all()
    return L


# ------------------------------------------------------------------ S7
def s7_cell_lines():
    C = pd.read_csv(F1 / "singlecell_by_context.csv")
    P = pd.read_csv(F2 / "bootstrap.csv")
    fig = plt.figure(figsize=(FW, 4.3))
    title(fig, 0.985, "a", "Reduction in mean MSE with nearer anchors, by cell line")
    title(fig, 0.985, "b", "Labels with lower error", x=0.69)
    ax = fig.add_axes([0.2, 0.13, 0.44, 0.72]); bx = fig.add_axes([0.73, 0.13, 0.24, 0.72])
    rows = [(q, r) for q in (0.1, 1.0) for r in RULES]
    ys = [0, 1, 2, 3.6, 4.6, 5.6]
    for y, (q, r) in zip(ys, rows):
        p = P[(np.isclose(P.query_uM, q)) & (P.rule == r)].iloc[0]
        ax.plot([100 * p.red_lo, 100 * p.red_hi], [y - 0.3] * 2, color=INK, lw=1.4, zorder=3)
        ax.plot(100 * p.reduction, y - 0.3, "D", color=INK, ms=5, zorder=4)
        for k, cl in enumerate(CLS):
            c = C[(C.context == cl) & np.isclose(C.query_uM, q) & (C.rule == r)].iloc[0]
            yy = y - 0.08 + 0.17 * k; lo, hi = 100 * c.lo, 100 * c.hi
            col = TEAL if c.lo > 0 else GREY
            ax.plot([max(lo, -100), min(hi, 100)], [yy] * 2, color=col, lw=1.0, zorder=2)
            if lo < -100: ax.annotate("", (-101, yy), xytext=(-92, yy), arrowprops=dict(arrowstyle="-|>,head_length=0.3,head_width=0.15", color=col, lw=1.0))
            ax.plot(100 * c.est, yy, CLM[cl], ms=4, mfc="white" if c.lo <= 0 else TEAL, mec=col, mew=0.9, zorder=3)
            v = 100 * c.improved / c.n
            bx.plot([0, v], [yy, yy], color=LIGHT, lw=1.0, zorder=2)
            bx.plot(v, yy, CLM[cl], ms=4, mfc=TF if v > 50 else "white", mec=TEAL if v > 50 else GREY, mew=0.9, zorder=3)
    ax.axvline(0, color=REF, lw=0.9, ls="--", zorder=1)
    ax.set_xlim(-102, 100); ax.set_xticks([-100, -50, 0, 50, 100])
    for a in (ax, bx):
        a.set_ylim(6.1, -0.8); a.set_yticks(ys); a.tick_params(axis="y", length=0); a.spines["left"].set_visible(False); clean(a)
    ax.set_yticklabels([RLAB[r] for q, r in rows]); bx.set_yticklabels([])
    T = ax.get_yaxis_transform()
    for yy, d in ((-0.65, "Query 0.1 µM"), (2.95, "Query 1 µM")):
        ax.text(-0.42, yy, d, transform=T, fontsize=8, fontweight="bold", color=INK, va="center")
    ax.set_xlabel("Reduction in mean MSE (%)")
    bx.axvline(50, color=REF, lw=0.9, ls="--", zorder=1); bx.set_xlim(0, 100); bx.set_xticks([0, 50, 100])
    bx.set_xlabel("Labels lower with nearer (%)")
    h = [Line2D([], [], marker="D", ls="-", color=INK, ms=4.5, lw=1.4, label="All cell lines (22 drugs)")] + \
        [Line2D([], [], marker=CLM[c], ls="", mfc="white", mec=GREY, ms=4.5, label=c) for c in CLS] + \
        [Line2D([], [], marker="o", ls="-", color=TEAL, ms=4, lw=1, label="Interval above zero (a) or > 50% (b)")]
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncol=5, fontsize=7, handlelength=1.8, columnspacing=1.2)
    save_rgb(fig, "FigureS7.png")


# ------------------------------------------------------------------ S8
def s8_heatmaps():
    L = u2os_losses(); L = L[L.method == "concentration_linear"]
    W = L.pivot_table(index=["batch", "treatment", "query_uM"], columns="policy", values="loss").reset_index()
    W["r"] = W.n / W.e
    D = pd.read_csv(F1 / "u2os_drugs.csv")
    gm = D.groupby("drug_label").nearest_over_endpoint.apply(lambda v: np.exp(np.log(v).mean())).sort_values()
    order = list(gm.index)
    # check: drug ratios reproduce the stored values
    chk = W.groupby(["batch", "treatment"])[["n", "e"]].mean(); chk = (chk.n / chk.e).rename("r").reset_index()
    m = chk.merge(D, left_on=["batch", "treatment"], right_on=["batch", "drug_label"])
    assert len(m) == 42 and np.allclose(m.r, m.nearest_over_endpoint, rtol=1e-6), "drug ratios differ"
    fig = plt.figure(figsize=(FW, 4.6))
    norm = TwoSlopeNorm(vmin=-4.5, vcenter=0, vmax=1.5)
    for k, b in enumerate((1, 2, 3)):
        x0 = 0.19 + k * 0.225
        title(fig, 0.985, "abc"[k], f"Preparation {b}", x=x0 - 0.035)
        ax = fig.add_axes([x0, 0.27, 0.18, 0.63])
        M = W[W.batch == b].pivot(index="treatment", columns="query_uM", values="r").reindex(order)
        Z = np.log2(M.values)
        ax.imshow(Z, cmap=DIV, norm=norm, aspect="auto")
        for i in range(Z.shape[0]):
            for j in range(Z.shape[1]):
                if M.values[i, j] >= 1: ax.plot(j, i, "o", ms=1.6, color=INK)
        ax.set_xticks(range(6)); ax.set_xticklabels(QLAB, rotation=90, fontsize=6.5)
        ax.set_yticks(range(len(order)))
        ax.set_yticklabels([r"($\it{S}$)-Crizotinib" if o == "(S)-Crizotinib" else o for o in order] if k == 0 else [], fontsize=6.8)
        ax.tick_params(length=0)
        for s in ax.spines.values(): s.set_visible(False)
        n1 = int((M.values < 1).sum()); ax.text(2.5, -0.75, f"{n1} of 84 pairs below 1", ha="center", va="bottom", fontsize=6.8, color=TEAL)
        if k == 1: ax.set_xlabel("Query dose (µM)", labelpad=3)
    title(fig, 0.985, "d", "Per query", x=0.845)
    dx = fig.add_axes([0.88, 0.27, 0.095, 0.63])
    for k, b in enumerate((1, 2, 3)):
        M = W[W.batch == b].pivot(index="treatment", columns="query_uM", values="r")
        dx.plot((M.values < 1).sum(0), np.arange(6) + (k - 1) * 0.25, SH[b], ms=3.4, color=INK, ls="", zorder=3)
    dx.set_ylim(5.6, -0.6); dx.set_yticks(range(6)); dx.set_yticklabels(QLAB, fontsize=6.5); dx.set_xlim(0, 14.5); dx.set_xticks([0, 7, 14])
    dx.set_xlabel("Drugs below 1\n(of 14)", fontsize=7); clean(dx); dx.tick_params(axis="y", length=0)
    cax = fig.add_axes([0.3, 0.05, 0.3, 0.022])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=DIV), cax=cax, orientation="horizontal")
    cb.set_ticks(np.log2([1 / 16, 1 / 4, 1 / 2, 1, 2])); cb.set_ticklabels(["1/16", "1/4", "1/2", "1", "2"]); cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(labelsize=6.5); cax.set_title("MSE ratio, nearer/endpoint (log scale; dot = ratio ≥ 1)", fontsize=7, pad=3)
    fig.legend(handles=[Line2D([], [], marker=SH[b], ls="", color=INK, ms=3.8, label=f"Prep. {b}") for b in (1, 2, 3)],
               loc="lower right", bbox_to_anchor=(0.995, 0.02), ncol=3, fontsize=6.8, handletextpad=0.3, columnspacing=0.8)
    save_rgb(fig, "FigureS8.png")


# ------------------------------------------------------------------ S9
def s9_vehicle():
    L = u2os_losses()
    G = L.groupby(["method", "batch", "treatment", "policy"]).agg(loss=("loss", "mean"), veh=("vehicle_loss", "mean")).reset_index()
    G["rv"] = G.loss / G.veh
    # check preparation-level means against the stored values
    V = pd.read_csv(W / "u2os_vehicle" / "u2os_rules_vehicle.csv")
    for _, r in V.iterrows():
        g = L[(L.method == r.rule) & (L.batch == r.batch)]
        assert np.isclose(g[g.policy == "n"].groupby("treatment").loss.mean().mean() * 1e9, r.nearest_mse, rtol=1e-5)
    D = G.groupby(["method", "treatment", "policy"]).rv.apply(lambda v: np.exp(np.log(v).mean())).unstack("policy").reset_index()
    order = list(D[D.method == "concentration_linear"].sort_values("n").treatment)
    fig = plt.figure(figsize=(FW, 4.4))
    for k, r in enumerate(RULES):
        x0 = 0.135 + k * 0.3
        title(fig, 0.985, "abc"[k], RLAB[r], x=x0 - 0.12)
        ax = fig.add_axes([x0, 0.12, 0.2, 0.74])
        d = D[D.method == r].set_index("treatment").reindex(order)
        for i, (dn, row) in enumerate(d.iterrows()):
            ax.plot([row.e, row.n], [i, i], color=LIGHT, lw=1.6, zorder=1)
            ax.plot(row.e, i, "s", ms=4.2, mfc=BF, mec=BRN, mew=0.8, zorder=3)
            ax.plot(row.n, i, "o", ms=4.4, mfc=TF, mec=TEAL, mew=0.9, zorder=4)
        ax.axvline(1, color=REF, lw=0.9, ls="--", zorder=0)
        ax.set_xscale("log"); ax.set_xlim(0.015, 12); ax.set_xticks([0.03, 0.1, 0.3, 1, 3, 10]); ax.set_xticklabels(["0.03", "0.1", "0.3", "1", "3", "10"], fontsize=6.6); ax.minorticks_off()
        ax.set_ylim(len(order) - 0.4, -0.6); ax.set_yticks(range(len(order)))
        ax.set_yticklabels([r"($\it{S}$)-Crizotinib" if o == "(S)-Crizotinib" else o for o in order], fontsize=6.6)
        clean(ax); ax.spines["left"].set_visible(True); ax.tick_params(axis="y", length=2.5)
        nb = int((d.n < 1).sum()); eb = int((d.e < 1).sum())
        ax.text(0.03, 0.01, f"Below vehicle\n(of 14 drugs):\n{nb} nearer\n{eb} endpoint", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.2, color=GREY, linespacing=1.15)
        if k == 1: ax.set_xlabel("Mean MSE / vehicle MSE, geometric mean over preparations (log scale)")
    fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc=TF, mec=TEAL, ms=4.5, label="Nearer anchors"),
                        Line2D([], [], marker="s", ls="", mfc=BF, mec=BRN, ms=4.5, label="Endpoint anchors"),
                        Line2D([], [], color=REF, ls="--", lw=0.9, label="Vehicle (no change)")],
               loc="upper center", bbox_to_anchor=(0.535, 0.955), ncol=3, fontsize=7, columnspacing=1.4)
    save_rgb(fig, "FigureS9.png")


# ------------------------------------------------------------------ S10
def s10_robustness():
    R = json.load(open(ANALYSES / "robustness_results.json"))
    A = pd.read_csv(W / "distance_and_measures" / "alt_measures.csv")
    S11 = pd.read_csv(W / "supplementary" / "S11_u2os_all_rules_and_references.csv")
    S5 = pd.read_csv(W / "supplementary" / "S05_gsm_anchor_policy.csv")
    BS = pd.read_csv(F2 / "bootstrap.csv")
    nm = {"cl": "Concentration linear", "am": "Anchor mean", "ll": "Log linear"}
    fig = plt.figure(figsize=(FW, 6.2))
    # a: U2OS ratios by measure
    title(fig, 0.985, "a", "U2OS: error ratio under three error measures")
    ax = fig.add_axes([0.2, 0.62, 0.38, 0.27])
    meas = [("MSE (primary)", INK), ("MSE on log(1 + 10⁴x)", GREY), ("MSE without top 1% features", "white")]
    for i, m in enumerate(("cl", "am", "ll")):
        for j, (lab, c) in enumerate(meas):
            y = i + (j - 1) * 0.22
            for b in (1, 2, 3):
                if j == 0: v = float(S11[(S11.Batch == b) & S11.Rule.str.startswith(nm[m]) & (S11["Anchor reference"] == "drug matched")]["Nearest / endpoint"].iloc[0])
                elif j == 1: v = float(A[(A.screen == "U2OS") & (A.setting == f"prep{b}") & (A.rule == m)].log_ratio.iloc[0])
                else: v = R["u2os"]["top1"][f"{m}_prep{b}"]["ratio"]
                ax.plot(v, y, SH[b], ms=3.8, mfc=c, mec=INK if c == "white" else c, mew=0.8, zorder=3)
    ax.axvline(1, color=REF, lw=0.9, ls="--"); ax.set_xscale("log"); ax.set_xlim(0.12, 1.3); ax.minorticks_off()
    ax.set_xticks([0.125, 0.25, 0.5, 1]); ax.set_xticklabels(["0.125", "0.25", "0.5", "1"])
    ax.set_ylim(2.5, -0.5); ax.set_yticks(range(3)); ax.set_yticklabels([RLAB[RS[m]] for m in ("cl", "am", "ll")])
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); clean(ax); ax.set_xlabel("Ratio, nearer/endpoint (log scale)")
    hp = [Line2D([], [], marker=SH[b], ls="", color=INK, ms=3.6, label=f"Preparation {b}") for b in (1, 2, 3)]
    hm = [Line2D([], [], marker="o", ls="", mfc=c, mec=INK if c == "white" else c, ms=4, label=l) for l, c in meas]
    fig.legend(handles=[h for pair in zip(hp, hm) for h in pair],
               loc="upper center", bbox_to_anchor=(0.39, 0.955), ncol=3, fontsize=6.6, columnspacing=1.0, handletextpad=0.3)
    # b: U2OS correlations
    title(fig, 0.985, "b", "Correlation of responses", x=0.635)
    bx = fig.add_axes([0.685, 0.62, 0.285, 0.27])
    for i, m in enumerate(("cl", "am", "ll")):
        for j, (key, lab) in enumerate((("pearson", "Pearson"), ("spearman", "Spearman"))):
            y = i + (j - 0.5) * 0.36
            for b in (1, 2, 3):
                if key == "pearson":
                    r = A[(A.screen == "U2OS") & (A.setting == f"prep{b}") & (A.rule == m)].iloc[0]; n_, e_ = r.corr_near, r.corr_end
                else:
                    r = R["u2os"]["spearman"][f"{m}_prep{b}"]; n_, e_ = r["near"], r["end"]
                bx.plot([e_, n_], [y, y], color=LIGHT, lw=1, zorder=1)
                bx.plot(e_, y, SH[b], ms=3.4, mfc=BF, mec=BRN, mew=0.7, zorder=2); bx.plot(n_, y, SH[b], ms=3.4, mfc=TF, mec=TEAL, mew=0.7, zorder=3)
            bx.text(0.17, y, lab[0], fontsize=6.3, color=GREY, va="center", ha="left")
    bx.set_xlim(0.15, 0.75); bx.set_ylim(2.6, -0.6); bx.set_yticks(range(3)); bx.set_yticklabels([])
    bx.tick_params(axis="y", length=0); bx.spines["left"].set_visible(False); clean(bx); bx.set_xlabel("Mean correlation (P, Pearson; S, Spearman)", fontsize=7)
    # c: single-cell ratios by measure
    title(fig, 0.535, "c", "Single-cell: error ratio under three measures")
    cx = fig.add_axes([0.2, 0.09, 0.38, 0.38])
    rows = [(q, m) for q in ("0.1", "1") for m in ("am", "cl", "ll")]
    ys = [0, 1, 2, 3.5, 4.5, 5.5]
    for y, (q, m) in zip(ys, rows):
        s5 = S5[np.isclose(S5["Query (micromolar)"].astype(float), float(q)) & (S5["Affine rule"] == nm[m])].iloc[0]
        vals = [s5["Nearest MSE"] / s5["Endpoint MSE"],
                float(A[(A.screen == "single-cell") & (A.setting == f"{q} uM") & (A.rule == m)].log_ratio.iloc[0]),
                R["sc"]["top1"][f"{q}_{m}"]["ratio"]]
        for j, ((lab, c), v) in enumerate(zip(meas, vals)):
            cx.plot(v, y + (j - 1) * 0.22, "D", ms=3.8, mfc=c, mec=INK if c == "white" else c, mew=0.8, zorder=3)
    cx.axvline(1, color=REF, lw=0.9, ls="--"); cx.set_xscale("log"); cx.set_xlim(0.4, 1.5); cx.minorticks_off()
    cx.set_xticks([0.5, 0.75, 1, 1.25]); cx.set_xticklabels(["0.5", "0.75", "1", "1.25"])
    cx.set_ylim(6.0, -0.9); cx.set_yticks(ys); cx.set_yticklabels([RLAB[RS[m]] for q, m in rows])
    cx.tick_params(axis="y", length=0); cx.spines["left"].set_visible(False); clean(cx); cx.set_xlabel("Ratio, nearer/endpoint (log scale)")
    T = cx.get_yaxis_transform()
    for yy, d in ((-0.7, "0.1 µM"), (2.8, "1 µM")): cx.text(-0.49, yy, d, transform=T, fontsize=7.5, fontweight="bold", color=INK, va="center")
    # d: drug-only vs drug + cell-line resampling
    title(fig, 0.535, "d", "Single-cell: resampling unit", x=0.635)
    dx = fig.add_axes([0.685, 0.09, 0.285, 0.38])
    for y, (q, m) in zip(ys, rows):
        b = BS[np.isclose(BS.query_uM, float(q)) & (BS.rule == RS[m])].iloc[0]; t = R["sc"]["twoway"][f"{q}_{m}"]
        dx.plot([100 * b.red_lo, 100 * b.red_hi], [y - 0.15] * 2, color=TEAL, lw=1.6); dx.plot(100 * b.reduction, y - 0.15, "o", ms=3.8, color=TEAL)
        dx.plot([max(100 * t["lo"], -60), 100 * t["hi"]], [y + 0.15] * 2, color=GREY, lw=1.6); dx.plot(100 * t["red"], y + 0.15, "o", ms=3.8, mfc="white", mec=GREY)
    dx.axvline(0, color=REF, lw=0.9, ls="--"); dx.set_xlim(-60, 90); dx.set_xticks([-50, 0, 50])
    dx.set_ylim(6.0, -0.9); dx.set_yticks(ys); dx.set_yticklabels([])
    dx.tick_params(axis="y", length=0); dx.spines["left"].set_visible(False); clean(dx); dx.set_xlabel("Reduction in mean MSE (%)")
    dx.legend(handles=[Line2D([], [], color=TEAL, marker="o", ms=3.5, label="Drugs resampled"),
                       Line2D([], [], color=GREY, marker="o", mfc="white", ms=3.5, label="Drugs and cell lines")],
              loc="lower center", bbox_to_anchor=(0.45, 1.0), fontsize=6.3, ncol=2, handlelength=1.6, columnspacing=0.8)
    bx.legend(handles=[Line2D([], [], marker="o", ls="", mfc=TF, mec=TEAL, ms=4, label="Nearer"), Line2D([], [], marker="o", ls="", mfc=BF, mec=BRN, ms=4, label="Endpoint")],
              loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, fontsize=6.6, columnspacing=1.0, handletextpad=0.3)
    save_rgb(fig, "FigureS10.png")


# ------------------------------------------------------------------ S11
def s11_models():
    U = pd.read_csv(W / "learned_models" / "u2os_model_losses.csv"); S = pd.read_csv(W / "learned_models" / "sc_model_losses.csv")
    fig = plt.figure(figsize=(FW, 5.0))
    lim = (1e-11, 1e-7)
    panels = [("a", "U2OS, Model 1", U, "model1"), ("b", "U2OS, Model 2", U, "model2"), ("c", "Single-cell, Model 1", S, "model1"), ("d", "Single-cell, Model 2", S, "model2")]
    for k, (L_, t, D, col) in enumerate(panels):
        x0 = 0.09 + k * 0.235
        title(fig, 0.985, L_, t, x=x0 - 0.07 if k == 0 else x0 - 0.035)
        ax = fig.add_axes([x0, 0.5, 0.18, 0.42])
        P = D.pivot_table(index=["unit", "drug", "query"], columns="policy", values=col)
        lo = P.nearer < P.endpoint
        ax.plot(P.endpoint[lo] , P.nearer[lo], "o", ms=2.2, color=TEAL, alpha=0.6, mew=0)
        ax.plot(P.endpoint[~lo], P.nearer[~lo], "o", ms=2.4, mfc="white", mec=BRN, mew=0.5, alpha=0.8)
        ax.plot(lim, lim, color=REF, lw=0.8, ls="--")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); ax.minorticks_off()
        ax.set_xticks([1e-11, 1e-9, 1e-7]); ax.set_yticks([1e-11, 1e-9, 1e-7]); clean(ax, None)
        ax.set_xlabel("Endpoint access (MSE)", fontsize=7)
        if k == 0: ax.set_ylabel("Nearer access (MSE)", fontsize=7)
        else: ax.set_yticklabels([])
        ax.text(0.04, 0.96, f"{int(lo.sum())} of {len(P)} tasks\nlower with nearer", transform=ax.transAxes, fontsize=6.5, color=TEAL, va="top")
    # e: model 1 seed spread
    title(fig, 0.33, "e", "Model 1: spread across five seeds, (max − min) / mean")
    ex = fig.add_axes([0.2, 0.08, 0.62, 0.17])
    groups = [("U2OS", U, "nearer"), ("U2OS", U, "endpoint"), ("Single-cell", S, "nearer"), ("Single-cell", S, "endpoint")]
    for i, (s, D, pol) in enumerate(groups):
        d = D[D.policy == pol]; v = (d.model1_seed_max - d.model1_seed_min) / d.model1
        c, f = (TEAL, TF) if pol == "nearer" else (BRN, BF)
        bp = ex.boxplot(100 * v, positions=[i], vert=False, widths=0.55, patch_artist=True, showfliers=False,
                        boxprops=dict(fc=f, ec=c, lw=0.8), medianprops=dict(color=c, lw=1.4), whiskerprops=dict(color=c, lw=0.8), capprops=dict(color=c, lw=0.8))
        ex.text(11.3, i, f"median {100 * np.median(v):.1f}%", fontsize=6.5, color=c, va="center")
    ex.set_yticks(range(4)); ex.set_yticklabels([f"{s}, {p} access" for s, _, p in groups]); ex.set_ylim(3.6, -0.6)
    ex.set_xlim(0, 11); ex.set_xlabel("Seed spread (% of mean MSE; boxes = quartiles, whiskers = 1.5 IQR)")
    ex.tick_params(axis="y", length=0); ex.spines["left"].set_visible(False); clean(ex)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=TEAL, ms=3.5, label="Lower error with nearer access"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec=BRN, ms=3.5, label="Higher error with nearer access")],
               loc="upper center", bbox_to_anchor=(0.55, 0.405), ncol=2, fontsize=7)
    save_rgb(fig, "FigureS11.png")


# ------------------------------------------------------------------ S12
def s12_drugs():
    P = pts.copy()
    rows = [(q, r) for q in (0.1, 1.0) for r in RULES]
    G = P.groupby(["query_uM", "rule", "drug"])[["nearest_MSE", "endpoint_MSE"]].sum()
    G["r"] = G.nearest_MSE / G.endpoint_MSE; G["d"] = G.endpoint_MSE - G.nearest_MSE
    M = G.r.unstack(["query_uM", "rule"])[rows]
    order = list(np.exp(np.log(M).mean(1)).sort_values().index)
    M = M.reindex(order)
    fig = plt.figure(figsize=(FW, 4.6))
    title(fig, 0.985, "a", "Error ratio for each drug, nearer/endpoint", x=0.09)
    ax = fig.add_axes([0.2, 0.2, 0.33, 0.66])
    norm = TwoSlopeNorm(vmin=-4.5, vcenter=0, vmax=1.5)
    Z = np.log2(M.values); ax.imshow(Z, cmap=DIV, norm=norm, aspect="auto")
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            if M.values[i, j] >= 1: ax.plot(j, i, "o", ms=1.6, color=INK)
    ax.set_xticks(range(6)); ax.set_xticklabels(["Anchor\nmean", "Conc.-\nlinear", "Log-\nlinear"] * 2, fontsize=6.3, linespacing=1.1)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=6.5); ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    ax.axvline(2.5, color="white", lw=2)
    ax.text(1, -1.0, "0.1 µM", ha="center", fontsize=7.5, fontweight="bold"); ax.text(4, -1.0, "1 µM", ha="center", fontsize=7.5, fontweight="bold")
    cax = fig.add_axes([0.22, 0.06, 0.29, 0.022])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=DIV), cax=cax, orientation="horizontal")
    cb.set_ticks(np.log2([1 / 16, 1 / 4, 1 / 2, 1, 2])); cb.set_ticklabels(["1/16", "1/4", "1/2", "1", "2"]); cb.outline.set_linewidth(0.5); cb.ax.tick_params(labelsize=6.5)
    cax.set_title("Ratio of summed MSE over each drug's labels (dot = ratio ≥ 1)", fontsize=7, pad=3)
    title(fig, 0.985, "b", "Reduction with each drug left out", x=0.6)
    bx = fig.add_axes([0.745, 0.2, 0.235, 0.66])
    ys = [0, 1, 2, 3.5, 4.5, 5.5]
    for y, (q, r) in zip(ys, rows):
        g = G.loc[(q, r)]; full = 100 * (1 - g.nearest_MSE.sum() / g.endpoint_MSE.sum())
        loo = [100 * (1 - g.drop(d).nearest_MSE.sum() / g.drop(d).endpoint_MSE.sum()) for d in g.index]
        bx.plot(sorted(loo), [y] * len(loo), "|", ms=7, mew=0.8, color=GREY, zorder=2)
        bx.plot([min(loo), max(loo)], [y, y], color=LIGHT, lw=3, zorder=1, solid_capstyle="butt")
        bx.plot(full, y, "D", ms=5, color=TEAL if full > 0 else BRN, zorder=3)
    bx.axvline(0, color=REF, lw=0.9, ls="--")
    bx.set_ylim(6.0, -0.9); bx.set_yticks(ys); bx.set_yticklabels([RLAB[r] for q, r in rows], fontsize=6.8)
    bx.tick_params(axis="y", length=0); bx.spines["left"].set_visible(False); clean(bx); bx.set_xlabel("Reduction in mean MSE (%)")
    T = bx.get_yaxis_transform()
    for yy, d in ((-0.7, "0.1 µM"), (2.8, "1 µM")): bx.text(-0.02, yy, d, transform=T, fontsize=7.5, fontweight="bold", color=INK, va="center", ha="right")
    bx.legend(handles=[Line2D([], [], marker="D", ls="", color=TEAL, ms=4.5, label="All 22 drugs"),
                       Line2D([], [], marker="|", ls="", color=GREY, ms=7, label="One drug left out")],
              loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, fontsize=6.6, columnspacing=1.0, handletextpad=0.3)
    save_rgb(fig, "FigureS12.png")


# ------------------------------------------------------------------ S13
def s13_quality():
    Gd = pd.read_csv(DATA / "single_cell" / "group_column_diagnostics.csv")
    Pw = pd.read_csv(DATA / "u2os" / "PLATE_WELL_DIAGNOSTICS.csv")
    fig = plt.figure(figsize=(FW, 5.4))
    # a: column assignment
    title(fig, 0.985, "a", "Single-cell screen: assignment of 266,662 RNA columns")
    steps = [("Monotherapy (retained)", 118972, TEAL), ("Vehicle (retained)", 13700, TEAL), ("Drug combinations", 73502, GREY),
             ("Below hash-ratio threshold", 26877, GREY), ("Below total-count threshold", 16881, GREY), ("Tied hash maxima", 8467, GREY),
             ("Trametinib alone", 7312, GREY), ("No hash call", 950, GREY), ("Outside well range", 1, GREY)]
    assert sum(s[1] for s in steps) == 266662
    ax = fig.add_axes([0.27, 0.62, 0.55, 0.31])
    for i, (n, v, c) in enumerate(steps):
        ax.barh(i, v, height=0.62, color=TF if c == TEAL else LIGHT, ec=c, lw=0.7, zorder=2)
        ax.text(v + 1500, i, f"{v:,}", va="center", fontsize=6.8, color=INK)
    ax.set_yticks(range(len(steps))); ax.set_yticklabels([s[0] for s in steps], fontsize=7); ax.set_ylim(len(steps) - 0.4, -0.6)
    ax.set_xlim(0, 135000); ax.set_xticks([0, 40000, 80000, 120000]); ax.set_xticklabels(["0", "40,000", "80,000", "120,000"])
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); clean(ax); ax.set_xlabel("RNA columns")
    # b: cells per group
    title(fig, 0.5, "b", "Single-cell screen: assigned cells per group")
    bx = fig.add_axes([0.1, 0.08, 0.5, 0.33])
    doses = [0.0, 0.01, 0.1, 1.0, 10.0]
    rng = np.random.default_rng(1)
    for k, cl in enumerate(CLS):
        for j, d in enumerate(doses):
            v = Gd[(Gd.context == cl) & np.isclose(Gd.dose, d)].positive_columns.values
            x = j + (k - 1) * 0.25
            bx.plot(x + rng.uniform(-0.07, 0.07, len(v)), v, CLM[cl], ms=2.4, mfc="none", mec=GREY, mew=0.5, alpha=0.8, zorder=2)
            bx.plot([x - 0.1, x + 0.1], [np.median(v)] * 2, color=INK, lw=1.6, zorder=3)
    bx.set_yscale("log"); bx.set_ylim(0.8, 6000); bx.set_yticks([1, 10, 100, 1000]); bx.set_yticklabels(["1", "10", "100", "1,000"]); bx.minorticks_off()
    bx.set_xticks(range(5)); bx.set_xticklabels(["Vehicle", "0.01", "0.1", "1", "10"]); bx.set_xlabel("Dose (µM)"); bx.set_ylabel("Cells per group"); clean(bx, "y")
    bx.legend(handles=[Line2D([], [], marker=CLM[c], ls="", mfc="none", mec=GREY, ms=4, label=c) for c in CLS] + [Line2D([], [], color=INK, lw=1.6, label="Median")],
              loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=4, fontsize=6.8, columnspacing=1.0, handletextpad=0.3)
    # c: U2OS wells
    title(fig, 0.5, "c", "U2OS screen: wells per plate", x=0.66)
    cx = fig.add_axes([0.73, 0.08, 0.25, 0.33])
    x = 0; labs = []
    for b in (1, 2, 3):
        for p, g in Pw[Pw.batch == b].groupby("plate", sort=True):
            t = g[g.treatment != "DMSO"].positive_wells.sum(); v = g[g.treatment == "DMSO"].positive_wells.sum(); pl = g.planned_wells.sum()
            assert t + v == pl
            cx.bar(x, t, color=TF, ec=TEAL, lw=0.6, width=0.7, zorder=2); cx.bar(x, v, bottom=t, color=LIGHT, ec=GREY, lw=0.6, width=0.7, zorder=2)
            x += 1
        labs.append(x - 2); x += 0.6
    cx.set_xticks(labs); cx.set_xticklabels(["Prep. 1", "Prep. 2", "Prep. 3"], fontsize=7); cx.tick_params(axis="x", length=0)
    cx.set_ylim(0, 420); cx.set_ylabel("Wells with positive library"); clean(cx, "y")
    cx.legend(handles=[Patch(fc=TF, ec=TEAL, lw=0.6, label="Drug wells (14 drugs × 8 doses × 3)"), Patch(fc=LIGHT, ec=GREY, lw=0.6, label="Vehicle wells")],
              loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=1, fontsize=6.5, handlelength=1.4)
    save_rgb(fig, "FigureS13.png")


if __name__ == "__main__":
    s7_cell_lines(); s8_heatmaps(); s9_vehicle(); s10_robustness(); s11_models(); s12_drugs(); s13_quality()
