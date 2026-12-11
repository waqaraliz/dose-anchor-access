from common import *
from matplotlib.lines import Line2D
TEAL="#126B67"; BRN="#9B4F1E"; GREY="#7A8587"; INK="#1F2A30"; LIGHT="#C9D2D0"
mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"]="standard"; mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.sf":"Liberation Sans"})
# Figure 4.
# 1. Single-cell screen (GSM7056151), post hoc: mean MSE with drug-matched anchor profiles divided by mean MSE with anchors pooled from other drugs at the same doses (target drug excluded), absolute composition space; log scale; ratios below 1 favor drug matching.
# 2. Panel a: nearer-anchor mean with anchors from the target's own replicate label (circle) or the opposite label (square); 118 labels at 0.1 µM, 119 at 1 µM.
# 3. Panels b, c: opposite-label anchors at 0.1 and 1 µM for each rule with nearer (teal) and endpoint (brown) anchors; diamond = all labels; grey open symbols = each cell line (38-40 labels).
dm=pd.read_csv(W/"singlecell_drug_matching"/"drug_matching.csv",encoding="utf-8-sig"); dm=dm[dm.space=="absolute"]
fig=plt.figure(figsize=(7.09,4.55))
def title(x,y,letter,text):
    fig.text(x,y,letter,fontsize=10,fontweight="bold",va="top",color=INK); fig.text(x+0.035,y,text,fontsize=9,fontweight="bold",va="top",color=INK)
XT=[0.5,0.75,1,1.5,2,3]; XL=["0.5","0.75","1","1.5","2","3"]
def xfmt(ax):
    ax.set_xscale("log"); ax.set_xlim(0.5,3.2); ax.set_xticks(XT); ax.set_xticklabels(XL); ax.minorticks_off()
    ax.axvline(1,color="#9AA4A6",lw=0.9,ls="--",zorder=1)
    ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
def band(ax,y0,y1): ax.axhspan(y0,y1,color="#F3F5F5",lw=0,zorder=0)
# a
title(0.02,0.985,"a","At 1 µM, drug matching reversed when anchors came from the opposite label")
aa=fig.add_axes([0.27,0.745,0.6,0.12])
for i,q in enumerate((0.1,1.0)):
    sel=lambda t: dm[(dm.transfer==t)&(dm.query_uM==q)&(dm.method=="anchor_mean")&(dm.policy=="nearest")&(dm.stratum=="all")].matched_over_other.iloc[0]
    s,o=sel("same_label"),sel("opposite_label")
    if i==0: band(aa,i-0.5,i+0.5)
    aa.plot([s,o],[i,i],color=LIGHT,lw=2.2,solid_capstyle="butt",zorder=1)
    aa.plot(s,i,"o",color=TEAL,ms=6.5,zorder=3); aa.plot(o,i,"s",mfc="white",mec=TEAL,mew=1.6,ms=6,zorder=3)
    aa.text(s,i-0.3,f"{s:.2f}",ha="center",va="bottom",fontsize=7,color=INK); aa.text(o,i-0.3,f"{o:.2f}",ha="center",va="bottom",fontsize=7,color=INK)
    aa.text(-0.04,i,f"{q:g} µM query",transform=aa.get_yaxis_transform(),ha="right",va="center",fontsize=7.5)
xfmt(aa); aa.set_ylim(1.5,-0.75); aa.set_yticks([])
aa.set_xlabel("Mean MSE ratio, drug-matched / other-drug (log scale)")
aa.legend(handles=[Line2D([],[],marker="o",ls="",color=TEAL,ms=5.5,label="Same-label anchors"),Line2D([],[],marker="s",ls="",mfc="white",mec=TEAL,mew=1.4,ms=5.2,label="Opposite-label anchors")],
          loc="lower left",bbox_to_anchor=(-0.02,1.0),ncol=2,fontsize=6.8,handletextpad=0.3,columnspacing=1.2)
aa.text(0.995,1.03,"Nearer-anchor mean, all labels",transform=aa.transAxes,ha="right",va="bottom",fontsize=6.8,color=GREY)
# b, c rows: rule x policy
RN={"anchor_mean":"Anchor mean","concentration_linear":"Concentration-linear","log_linear":"Log-linear"}
PN={"nearest":"Nearer","endpoints":"Endpoint"}; PC={"nearest":TEAL,"endpoints":BRN}
rows=[(m,p) for m in ("anchor_mean","concentration_linear","log_linear") for p in ("nearest","endpoints")]
Y=[0,0.8,2.1,2.9,4.2,5.0]
SH={"A172":"o","T98G":"s","U87MG":"^"}
heads=((0.1,"b","Opposite label, 0.1 µM: pooled ratios near 1",0.02),(1.0,"c","Opposite label, 1 µM: highest in A172",0.545))
for k,(q,letter,head,tx) in enumerate(heads):
    title(tx,0.59,letter,head)
    ax=fig.add_axes([0.27+k*0.405,0.09,0.3,0.4])
    d=dm[(dm.transfer=="opposite_label")&(dm.query_uM==q)]
    for g in range(3): 
        if g%2==0: band(ax,Y[2*g]-0.45,Y[2*g+1]+0.45)
    for (m,p),y in zip(rows,Y):
        dd=d[(d.method==m)&(d.policy==p)]
        for cl in SH: ax.plot(dd[dd.stratum==cl].matched_over_other.iloc[0],y,SH[cl],ms=4.6,mfc="white",mec=GREY,mew=1.0,zorder=2)
        ax.plot(dd[dd.stratum=="all"].matched_over_other.iloc[0],y,"D",color=PC[p],ms=6.5,mec="white",mew=0.6,zorder=3)
    xfmt(ax); ax.set_ylim(5.55,-0.55); ax.set_yticks(Y)
    if k==0:
        ax.set_yticklabels([PN[p] for m,p in rows])
        for t,(m,p) in zip(ax.get_yticklabels(),rows): t.set_color(PC[p])
        for g,m in enumerate(("anchor_mean","concentration_linear","log_linear")):
            ax.text(-0.27,(Y[2*g]+Y[2*g+1])/2,RN[m],transform=ax.get_yaxis_transform(),ha="right",va="center",fontsize=7.5,fontweight="bold")
    else: ax.set_yticklabels([])
    ax.set_xlabel("Drug-matched / other-drug (log scale)")
fig.legend(handles=[Line2D([],[],marker="D",ls="",color=TEAL,ms=5.5,label="All labels, nearer"),Line2D([],[],marker="D",ls="",color=BRN,ms=5.5,label="All labels, endpoint")]
           +[Line2D([],[],marker=SH[c],ls="",mfc="white",mec=GREY,mew=1.0,ms=4.8,label=c) for c in SH],
           loc="upper center",bbox_to_anchor=(0.55,0.555),ncol=5,fontsize=6.8,handletextpad=0.3,columnspacing=1.3)
save_rgb(fig, "Figure4.png")
