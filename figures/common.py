"""Shared settings and source data for the figure scripts."""
import logging, os, pathlib
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = pathlib.Path(__file__).resolve().parent
W = HERE / "source_data"
F1, F2 = W / "u2os_primary", W / "singlecell_primary"
OUT = pathlib.Path(os.environ.get("FIGURE_OUT", HERE / "output")); OUT.mkdir(parents=True, exist_ok=True)

# Figure palette. Brown = endpoint anchors, teal = nearer anchors; pale fill, dark edge.
TEAL, TF = "#126B67", "#9FD3CB"    # nearer anchors: line/edge, fill
BRN, BF  = "#9B4F1E", "#E8BE98"    # endpoint anchors: line/edge, fill
INK, GREY = "#1F2A30", "#7A8587"   # primary text and marks, secondary text
LIGHT, GRID, REF, GUIDE = "#C9D2D0", "#E6EAEA", "#8E9899", "#9AA4A6"
                                   # light rules, gridlines, reference lines, dotted guides
FONT = "Liberation Sans"   # metric-compatible with Arial
RULES = ["anchor_mean", "concentration_linear", "log_linear"]
RFULL = {"anchor_mean": "Anchor mean", "concentration_linear": "Concentration-linear", "log_linear": "Log-linear"}

refs = pd.read_csv(F1 / "u2os_refs.csv", encoding="utf-8-sig")
prep = pd.read_csv(F1 / "u2os_prep.csv", encoding="utf-8-sig")
drugs = pd.read_csv(F1 / "u2os_drugs.csv", encoding="utf-8-sig")
bs = pd.read_csv(F2 / "bootstrap.csv", encoding="utf-8-sig")
pts = pd.read_csv(F2 / "paired_points.csv", encoding="utf-8-sig"); pts["ratio"] = pts.nearest_MSE / pts.endpoint_MSE


def drug_boot(g, B=10000, seed=20261201):
    """Drug-clustered bootstrap of the reduction in mean MSE, 1 - nearer/endpoint."""
    dl = sorted(g.drug.unique()); r = np.random.default_rng(seed); ix = r.integers(0, len(dl), size=(B, len(dl)))
    S = g.groupby("drug")[["nearest_MSE", "endpoint_MSE"]].sum().reindex(dl).values
    return 1 - S[ix, 0].sum(1) / S[ix, 1].sum(1)


def apply_figure_style(font=FONT, sizes=(8, 7.5, 7)):
    base, secondary, tick = sizes
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [font, "Arial", "DejaVu Sans"],
        "font.size": base, "axes.labelsize": base, "axes.titlesize": base, "legend.fontsize": secondary,
        "xtick.labelsize": tick, "ytick.labelsize": tick, "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "legend.frameon": False, "figure.dpi": 200, "savefig.dpi": 300,
        "axes.titleweight": "normal", "axes.titlelocation": "left", "lines.linewidth": 1.5,
        "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42})


def save_rgb(fig, name):
    """Save at 300 dpi and flatten onto a white background."""
    from PIL import Image
    path = OUT / name
    fig.savefig(path, dpi=300); plt.close(fig)
    im = Image.open(path)
    if im.mode == "RGBA":
        bg = Image.new("RGB", im.size, (255, 255, 255)); bg.paste(im, mask=im.split()[3]); im = bg
    im.save(path, dpi=(300, 300))
    print("wrote", path)
