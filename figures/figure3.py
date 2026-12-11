from common import *
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
TEAL="#126B67"; BRN="#9B4F1E"; GREY="#7A8587"; INK="#1F2A30"; LIGHT="#C9D2D0"; TBAR="#A9CFCB"
mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"]="standard"; mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.sf":"Liberation Sans"})
# Figure 3.
# 1. Single-cell screen (GSM7056151): 123 labels (cell line x replicate label x drug) per query dose, MSE over 58,347 features.
# 2. Panels a-c: each label placed by its MSE with endpoint (x) and nearer (y) anchors; filled teal = lower error with nearer anchors, open brown = higher; circle = 0.1 µM, triangle = 1 µM; shared log axes.
# 3. Panel d: reduction in mean MSE with nearer anchors, 100 x (1 - nearer/endpoint); bar = estimate, line = 95% interval from 10,000 bootstrap resamples of the 22 drugs (as reported in the manuscript); filled dot = interval excludes zero.
# 4. Panel e: mean MSE / vehicle mean MSE on the same labels, nearer (teal circle) and endpoint (brown square) anchors with bootstrap 95% intervals (capped lines); log scale; rows shared with d.
fig=plt.figure(figsize=(7.09,6.7))
def title(x,y,letter,text):
    fig.text(x,y,letter,fontsize=10,fontweight="bold",va="top",color=INK); fig.text(x+0.035,y,text,fontsize=9,fontweight="bold",va="top",color=INK)
RN={"anchor_mean":"Anchor mean","concentration_linear":"Concentration-linear","log_linear":"Log-linear"}
MK={0.1:"o",1.0:"^"}
# ---- a-c
lo_=10**(np.log10(pts[["endpoint_MSE","nearest_MSE"]].min().min())-0.15); hi_=10**(np.log10(pts[["endpoint_MSE","nearest_MSE"]].max().max())+0.15)
Wd=0.225; Hd=Wd*7.09/6.7
for k,r in enumerate(RULES):
    x0=0.09+k*0.31; title(x0-0.085,0.988,"abc"[k],RN[r])
    ax=fig.add_axes([x0,0.655,Wd,Hd])
    ax.plot([lo_,hi_],[lo_,hi_],color="#9AA4A6",lw=0.9,ls="--",zorder=1)
    g=pts[pts.rule==r]; txt=[]
    for q in (0.1,1.0):
        gg=g[g.query_uM==q]; m=gg.ratio<1
        ax.scatter(gg.endpoint_MSE[m],gg.nearest_MSE[m],s=11,marker=MK[q],color=TEAL,alpha=0.75,lw=0,zorder=3)
        ax.scatter(gg.endpoint_MSE[~m],gg.nearest_MSE[~m],s=11,marker=MK[q],facecolor="white",edgecolor=BRN,lw=0.7,alpha=0.85,zorder=2)
        txt.append(f"{q:g} µM: {int(m.sum())} of {len(gg)} labels lower")
    fig.text(x0-0.05,0.957,"\n".join(txt),fontsize=6.8,color=TEAL,va="top",linespacing=1.35)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo_,hi_); ax.set_ylim(lo_,hi_); ax.minorticks_off()
    ax.set_xticks([1e-10,1e-8,1e-6]); ax.set_yticks([1e-10,1e-8,1e-6]); ax.set_xlabel("MSE, endpoint anchors")
    ax.set_ylabel("MSE, nearer anchors",labelpad=2)
fig.legend(handles=[Line2D([],[],marker="o",ls="",color=GREY,ms=4.5,label="0.1 µM query"),Line2D([],[],marker="^",ls="",color=GREY,ms=4.5,label="1 µM query"),
                    Line2D([],[],marker="o",ls="",color=TEAL,ms=4.8,label="Lower with nearer anchors"),Line2D([],[],marker="o",ls="",mfc="white",mec=BRN,mew=1.1,ms=4.8,label="Higher with nearer anchors")],
           loc="upper center",bbox_to_anchor=(0.5,0.565),ncol=4,fontsize=7,handletextpad=0.4,columnspacing=1.4,handlelength=1.8,handleheight=0.45)
# ---- shared row layout for d and e
rows=[]; Y=[]
for g,r in enumerate(RULES):
    for j,q in enumerate((0.1,1.0)): rows.append((q,r)); Y.append(g*2.7+j*1.0)
def rowfmt(ax,labels):
    for g in range(3):
        if g%2==0: ax.axhspan(g*2.7-0.55,g*2.7+1.55,color="#F3F5F5",lw=0,zorder=0)
    ax.set_yticks(Y); ax.set_ylim(Y[-1]+0.75,-0.75); ax.tick_params(axis="y",length=0); ax.spines["left"].set_visible(False)
    if labels:
        ax.set_yticklabels([f"{q:g} µM" for q,r in rows])
        for t in ax.get_yticklabels(): t.set_color(GREY)
        for g,r in enumerate(RULES): ax.text(-0.075/ax.get_position().width,g*2.7+0.5,RN[r],transform=ax.get_yaxis_transform(),ha="right",va="center",fontsize=7.8,fontweight="bold",color=INK)
    else: ax.set_yticklabels([])
def cap(ax,lo,hi,y,c,lw=1.1,h=0.13):
    ax.plot([lo,hi],[y,y],color=c,lw=lw,zorder=2)
    for xx in (lo,hi): ax.plot([xx,xx],[y-h,y+h],color=c,lw=lw,zorder=2)
# ---- d
title(0.01,0.49,"d","Lower mean error in all six comparisons")
ad=fig.add_axes([0.245,0.125,0.315,0.32]); rowfmt(ad,True)
for (q,r),y in zip(rows,Y):
    b=bs[(bs.query_uM==q)&(bs.rule==r)].iloc[0]; e,l,h=100*b.reduction,100*b.red_lo,100*b.red_hi; sig=l>0
    ad.barh(y,e,height=0.55,color=TBAR,lw=0,zorder=1); cap(ad,l,h,y,INK)
    ad.plot(e,y,"o",ms=5.6,color=INK,mfc=INK if sig else "white",mew=1.3,zorder=3)
    ad.text(1.03,y,f"{e:.1f}%",transform=ad.get_yaxis_transform(),ha="left",va="center",fontsize=7,color=INK if sig else GREY,fontweight="bold" if sig else "normal")
ad.axvline(0,color="#9AA4A6",lw=0.9,ls="--",zorder=1)
ad.text(0,1.01,"No change",transform=ad.get_xaxis_transform(),ha="center",va="bottom",fontsize=6.8,color=GREY)
ad.set_xlim(-30,82); ad.set_xticks([-25,0,25,50,75]); ad.set_xlabel("Mean MSE reduction (%)")
ad.legend(handles=[Line2D([],[],marker="o",ls="-",color=INK,ms=5,label="95% CI excludes 0"),Line2D([],[],marker="o",ls="-",color=INK,mfc="white",ms=5,label="95% CI includes 0")],
          loc="upper center",bbox_to_anchor=(0.5,-0.235),ncol=2,fontsize=6.8,handlelength=1.6,columnspacing=1.2)
# ---- e
title(0.625,0.49,"e","Nearer anchors beat vehicle at 0.1 µM")
ae=fig.add_axes([0.69,0.125,0.275,0.32]); rowfmt(ae,False)
for (q,r),y in zip(rows,Y):
    b=bs[(bs.query_uM==q)&(bs.rule==r)].iloc[0]
    for v,lo,hi,dy,c,mk,ms in ((b.near_over_veh,b.nv_lo,b.nv_hi,-0.16,TEAL,"o",5),(b.end_over_veh,b.ev_lo,b.ev_hi,0.16,BRN,"s",4.6)):
        cap(ae,lo,hi,y+dy,c,lw=1.2,h=0.09); ae.plot(v,y+dy,mk,color=c,ms=ms,zorder=3)
ae.axvline(1,color="#9AA4A6",lw=0.9,ls="--",zorder=1)
ae.text(1,1.01,"Equal to vehicle",transform=ae.get_xaxis_transform(),ha="center",va="bottom",fontsize=6.8,color=GREY)
ae.set_xscale("log"); ae.set_xlim(0.22,3); ae.set_xticks([0.25,0.5,1,2]); ae.set_xticklabels(["0.25","0.5","1","2"]); ae.minorticks_off()
ae.set_xlabel("Mean MSE / vehicle (log scale)")
ae.legend(handles=[Line2D([],[],marker="o",ls="-",color=TEAL,ms=5,label="Nearer anchors"),Line2D([],[],marker="s",ls="-",color=BRN,ms=4.6,label="Endpoint anchors")],
          loc="upper center",bbox_to_anchor=(0.5,-0.235),ncol=2,fontsize=6.8,handlelength=1.6,columnspacing=1.2)
save_rgb(fig, "Figure3.png")
