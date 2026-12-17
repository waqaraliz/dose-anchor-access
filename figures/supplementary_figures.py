"""Supplementary Figures S1-S6."""
import csv
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import logging
import matplotlib
matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "output"
OUT.mkdir(exist_ok=True)
DATA = ROOT / "source_data" / "supplementary"
PAPER = "#FFFFFF"
INK = "#172629"
SOFT = "#DDE5E2"
PALE = "#EFF5F2"
TEAL = "#126B67"
OCHRE = "#9B6222"
GRAY = "#687577"
RED = "#A84134"
PURPLE = "#565A91"
LIGHT_TEAL = "#96C9C0"
W = 7.1
plt.rcParams.update({
    "font.family": ["Arial","Liberation Sans"], "font.size": 9.3, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": INK, "axes.linewidth": .65,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelsize": 9.1, "xtick.labelsize": 8.4, "ytick.labelsize": 8.4,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.width": .65,
    "ytick.major.width": .65, "xtick.major.size": 3, "ytick.major.size": 3,
    "legend.fontsize": 8.3, "legend.frameon": False, "pdf.fonttype": 42,
    "svg.fonttype": "none", "axes.axisbelow": True,
})

RULES = ["anchor_mean", "concentration_linear", "log_linear"]
RNAME = dict(zip(RULES, ["Anchor mean", "Concentration-linear", "Log-linear"]))
SHORT = dict(zip(RULES, ["Mean", "Linear", "Log"]))
DOSE = ["0.1", "1"]
BATCH = ["1", "2", "3"]
BATCH_KEYS = list(zip([TEAL, OCHRE, PURPLE], ["o", "s", "^"]))
CONTEXT_KEYS = list(zip([INK, TEAL, OCHRE, PURPLE], ["D", "o", "s", "^"]))
LIN = "concentration_linear"

def read(path, digest=None):
    if digest:
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))

def tab(number):
    return read(next(DATA.glob(f"S{number:02}_*.csv")))

def panel(ax, letter, title):
    ax.set_title(letter + "   " + title, loc="left", pad=7, fontsize=10.1, fontweight="semibold")

def grid(ax, axis="y"):
    ax.grid(axis=axis, color=SOFT, lw=.6)

def mark(color, marker, label):
    return Line2D([], [], color=color, marker=marker, markersize=5, linestyle="none", label=label)

def foot(fig, text, y=.02):
    fig.text(.075, y, text, fontsize=8, color=GRAY)

def save(fig, key):
    for fmt in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{key}.{fmt}", dpi=350, facecolor=PAPER)
    plt.close(fig)

def small_legend(ax, handles, **kw):
    return ax.legend(handles=handles, handletextpad=.35, columnspacing=1.2, borderaxespad=.15, **kw)

def ruled_grid(key, height, title, sub, rows, notes):
    fig = plt.figure(figsize=(W,height), facecolor=PAPER)
    ax = fig.add_axes([.065,.095,.88,.84])
    ax.set(xlim=(0,1),ylim=(0,1))
    ax.axis("off")
    ax.text(0,.98,title,fontsize=11,fontweight="bold",va="top")
    ax.text(0,.89,sub,fontsize=8.7,va="top",color=GRAY)
    xs = (0,.25,.64)
    for old, x in zip(("Comparison","Measurements available to the reference","What is compared"), xs):
        ax.text(x,.76,old,fontsize=8.7,fontweight="bold",va="top",color=TEAL)
    ax.axhline(.716, lw=1., color=TEAL)
    for i, row in enumerate(rows):
        y = .687 - i*.213
        if i%2 == 0:
            ax.add_patch(Rectangle((-.01,y-.184), 1.02,.184, fc=PALE, ec="none", clip_on=False))
        for j, (x, copy) in enumerate(zip(xs,row)):
            ax.text(x,y-.035,copy,fontsize=(9.2 if j==0 else 8.9),va="top",linespacing=1.28,
                    fontweight=("bold" if j==0 else "normal"))
        ax.axhline(y-.187, lw=.65, color=SOFT)
    foot(fig, notes, .032)
    save(fig,key)


def sign_counts():
    rows=tab(5)
    fig,ax=plt.subplots(figsize=(W,3.63))
    fig.subplots_adjust(left=.265,right=.965,top=.844,bottom=.185)
    vals=[tuple(map(int,r["Nearest lower / higher"].split(" / "))) for r in rows]
    assert len(vals)==6 and all(a+b==123 for a,b in vals)
    x=np.array([0,1,2,3.4,4.4,5.4])
    lo=[a for a,b in vals]; hi=[b for a,b in vals]
    a=ax.barh(x,lo,color=TEAL,height=.63,label="Nearer anchors lower error")
    b=ax.barh(x,hi,left=lo,color=OCHRE,height=.63,label="Nearer anchors higher error")
    for art in (a,b):
        ax.bar_label(art,label_type="center",color="white",fontsize=9,padding=0)
    ax.legend(loc="lower left",bbox_to_anchor=(-.025,1.05),ncol=2)
    ax.set(xlim=(0,123),ylim=(6,-.6),xlabel="Number of labels")
    ax.set_xticks([0,30,60,90,123])
    ax.axhline(2.7,c=SOFT,lw=.8)
    ax.set_yticks(x,[r["Query (micromolar)"]+" µM · "+r["Affine rule"] for r in rows],fontsize=8.3)
    grid(ax,"x")
    foot(fig,"Each row uses the same 123 labels.",.025)
    save(fig,"FigureS5")

def auxiliary():
    rows=tab(11)
    lookup={(r["Batch"],r["Rule"].split(" (")[0],r["Anchor reference"]):float(r["Nearest / endpoint"]) for r in rows}
    assert len(lookup)==18
    fig=plt.figure(figsize=(W,3.83))
    gs=fig.add_gridspec(1,2,left=.215,right=.97,bottom=.195,top=.775,wspace=.23)
    rule_names=["Concentration linear","Anchor mean","Log linear"]
    y=np.arange(3)
    for i,ref in enumerate(["drug matched","other drug mean"]):
        ax=fig.add_subplot(gs[0,i])
        for b,(c,s),off in zip(BATCH,BATCH_KEYS,[-.19,0,.19]):
            vv=[lookup[b,r,ref] for r in rule_names]
            ax.scatter(vv,y+off,color=c,marker=s,s=28,zorder=3)
        ax.set(xlim=(.24,1.10),ylim=(2.48,-.48),xticks=[.3,.5,.7,.9,1.0])
        ax.axvline(1,color=GRAY,ls="--",lw=.9)
        ax.set_yticks(y,rule_names if i==0 else [""]*3)
        grid(ax,"x")
        panel(ax,"ab"[i],["Drug-matched anchors","Other-drug anchors"][i])
    fig.legend(handles=[mark(c,s,"Preparation "+b) for b,(c,s) in zip(BATCH,BATCH_KEYS)],
               loc="upper center",bbox_to_anchor=(.57,.985),ncol=3)
    fig.text(.61,.097,"Nearest / endpoint equal-drug mean MSE",ha="center",fontsize=9)
    foot(fig,"Both panels use the complete 14-drug, six-query grid. Only drug-matched concentration-linear is primary.",.022)
    save(fig,"FigureS6")


if __name__=="__main__":
    from supplementary_schematics import draw_schematics
    draw_schematics()   # Supplementary Figs S1-S4
    sign_counts()       # Supplementary Fig. S5
    auxiliary()         # Supplementary Fig. S6
