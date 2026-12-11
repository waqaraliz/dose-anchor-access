from common import *
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
TEAL="#126B67"; BRN="#9B4F1E"; GREY="#7A8587"; INK="#1F2A30"
TF="#9FD3CB"; TF2="#D6EEEA"; BF="#E8BE98"
mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"]="standard"; mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.sf":"Liberation Sans"})
# Figure 6.
# 1. U2OS (GSE176150) preparation means and single-cell (GSM7056151) group means; drug-matched anchors; units and equal-weight averaging as in the primary analyses.
# 2. a: four central U2OS queries (0.03174-1.00144 uM); mean MSE with anchors one step (~3.2-fold) or two steps (~10-fold) from the query, or at the endpoints, divided by the adjacent-anchor MSE; bar = mean over the three preparations, dots = each preparation.
# 3. b: U2OS concentration-linear interpolation; reduction in mean MSE with nearer vs endpoint anchors at each query, 100 x (1 - nearer/endpoint), one line per preparation.
# 4. c: MSE after log(1 + 1e4 x), nearer/endpoint ratio; U2OS bars = mean over preparations (dots = preparations), single-cell bars = 123 labels per query dose.
# 5. d: Pearson correlation across features between predicted and observed vehicle-relative responses, mean over units, endpoint vs nearer anchors.
D=pd.read_csv(W/"distance_and_measures"/"distance.csv"); Q=pd.read_csv(W/"distance_and_measures"/"perquery.csv"); A=pd.read_csv(W/"distance_and_measures"/"alt_measures.csv")
RS={"am":"Anchor\nmean","cl":"Concentration-\nlinear","ll":"Log-\nlinear"}; ORD=["am","cl","ll"]
fig=plt.figure(figsize=(7.09,6.6))
def head(x,y,l,t): fig.text(x,y,l,fontsize=10,fontweight="bold",va="top",color=INK); fig.text(x+0.035,y,t,fontsize=8.5,fontweight="bold",va="top",color=INK)
def grid(ax): ax.yaxis.grid(True,color="#E6EAEA",lw=0.6,zorder=0); ax.set_axisbelow(True)
# ---- a
head(0.01,0.985,"a","U2OS: error rose with anchor distance")
ax=fig.add_axes([0.085,0.6,0.37,0.32]); bw=0.26
cols=[(1,TF,TEAL,None,"Adjacent (~3.2-fold)"),(2,TF2,TEAL,"////","Two steps (~10-fold)"),("E",BF,BRN,None,"Endpoints")]
for i,m in enumerate(ORD):
    for j,(k,fc,ec,h,lab) in enumerate(cols):
        s=D[(D.rule==m)&(D.queries==4)&(D.k.astype(str)==str(k))]; v=s.ratio_to_adjacent.mean(); x=i+(j-1)*bw
        ax.bar(x,v,width=bw*0.92,color=fc,edgecolor=ec,lw=0.8,hatch=h,zorder=2)
        ax.scatter(x+np.array([-0.06,0,0.06]),s.ratio_to_adjacent,s=7,color=INK,zorder=3,lw=0)
        if k!=1: ax.text(x,max(v,s.ratio_to_adjacent.max())+0.1,f"{v:.1f}×",ha="center",va="bottom",fontsize=6.4,fontweight="bold",color=INK)
ax.axhline(1,color="#8E9899",lw=0.8,ls="--",zorder=1)
ax.set_xticks(range(3)); ax.set_xticklabels([RS[m] for m in ORD],fontsize=6.8,linespacing=1.0); ax.tick_params(axis="x",length=0)
ax.set_ylim(0,4.6); ax.set_xlim(-0.55,2.55); ax.set_ylabel("Error relative to adjacent anchors"); grid(ax)
ax.legend(handles=[Patch(fc=fc,ec=ec,lw=0.8,hatch=h,label=lab) for k,fc,ec,h,lab in cols]+[Line2D([],[],marker="o",ls="",ms=3,color=INK,label="Each preparation")],
          loc="upper left",fontsize=6.4,frameon=False,handlelength=1.5,handleheight=0.9,labelspacing=0.35,borderaxespad=0.2)
# ---- b
head(0.535,0.985,"b","U2OS: error reduction grew with query concentration")
bx=fig.add_axes([0.62,0.6,0.355,0.32])
qs=sorted(Q["query"].unique()); MK={1:"o",2:"^",3:"s"}; SH={1:"#0B4744",2:TEAL,3:"#5FA8A1"}
for p in (1,2,3):
    s=Q[(Q.rule=="cl")&(Q.prep==p)].sort_values("query")
    bx.plot(s["query"],100*s.reduction,marker=MK[p],color=SH[p],ms=4.2,lw=1.2,label=f"Preparation {p}",zorder=3)
bx.set_xscale("log"); bx.set_xticks(qs); bx.set_xticklabels(["0.01","0.03","0.1","0.3","1","3.2"]); bx.minorticks_off()
bx.set_ylim(0,100); bx.set_yticks([0,25,50,75,100]); bx.set_xlabel("Query concentration (µM, log scale)"); bx.set_ylabel("Error reduction with nearer anchors (%)"); grid(bx)
bx.legend(loc="lower right",fontsize=6.4,frameon=False,handlelength=1.6)
bx.text(0.02,0.97,"Concentration-linear, drug-matched",transform=bx.transAxes,fontsize=6.4,color=GREY,va="top")
# ---- c and d: shared settings
sets=[("U2OS",ORD),("single-cell 0.1 µM",ORD),("single-cell 1 µM",ORD)]
xpos=[]; labs=[]; x=0
for g,rs in sets:
    for r in rs: xpos.append(x); labs.append({"am":"Anchor mean","cl":"Concentration-linear","ll":"Log-linear"}[r]); x+=1
    x+=0.6
def rowsfor():
    out=[]
    for r in ORD: out.append(A[(A.screen=="U2OS")&(A.rule==r)])
    for st in ("0.1 uM","1 uM"):
        for r in ORD: out.append(A[(A.screen=="single-cell")&(A.setting==st)&(A.rule==r)])
    return out
R=rowsfor()
def groups(axx,y):
    starts=[0,3.6,7.2]
    for s0,(g,_) in zip(starts,sets): axx.text(s0+1,y,{"U2OS":"U2OS","single-cell 0.1 µM":"Single-cell, 0.1 µM","single-cell 1 µM":"Single-cell, 1 µM"}[g],transform=axx.get_xaxis_transform(),ha="center",va="top",fontsize=6.8,fontweight="bold",color=INK)
head(0.01,0.47,"c","Nearer anchors lowered or matched log-scale error")
cx=fig.add_axes([0.085,0.17,0.37,0.24])
for xi,s in zip(xpos,R):
    v=s.log_ratio.mean(); cx.bar(xi,v,width=0.7,color=TF,edgecolor=TEAL,lw=0.8,zorder=2)
    if len(s)>1: cx.scatter(xi+np.array([-0.15,0,0.15]),s.log_ratio,s=7,color=INK,zorder=3,lw=0)
    cx.text(xi,max(v,s.log_ratio.max())+0.03,f"{v:.2f}",ha="center",va="bottom",fontsize=6.2,fontweight="bold",color=INK)
cx.axhline(1,color="#8E9899",lw=0.8,ls="--",zorder=1); cx.text(-0.5,1.015,"Equal error",fontsize=6.2,color=GREY,ha="left",va="bottom")
cx.set_xticks(xpos); cx.set_xticklabels(labs,fontsize=6.2,rotation=40,ha="right",rotation_mode="anchor"); cx.tick_params(axis="x",length=0)
cx.set_ylim(0,1.2); cx.set_xlim(-0.6,xpos[-1]+0.6); cx.set_ylabel("Log-scale MSE ratio"); grid(cx); groups(cx,-0.42)
head(0.535,0.47,"d","Correlation rose with nearer anchors in 8 of 9 settings")
dx=fig.add_axes([0.62,0.17,0.355,0.24]); bw2=0.36
for xi,s in zip(xpos,R):
    for dxx,col,fc,ec in ((-bw2/2,"corr_end",BF,BRN),(bw2/2,"corr_near",TF,TEAL)):
        v=s[col].mean(); dx.bar(xi+dxx,v,width=bw2*0.95,color=fc,edgecolor=ec,lw=0.8,zorder=2)
        dx.text(xi+dxx,v+0.015,f"{v:.2f}",ha="center",va="bottom",fontsize=5.6,fontweight="bold",color=INK,rotation=90)
dx.set_xticks(xpos); dx.set_xticklabels(labs,fontsize=6.2,rotation=40,ha="right",rotation_mode="anchor"); dx.tick_params(axis="x",length=0)
dx.set_ylim(0,1.0); dx.set_xlim(-0.6,xpos[-1]+0.6); dx.set_ylabel("Pearson r, vehicle-relative response"); grid(dx); groups(dx,-0.42)
fig.legend(handles=[Patch(fc=BF,ec=BRN,lw=0.8,label="Endpoint anchors"),Patch(fc=TF,ec=TEAL,lw=0.8,label="Nearer anchors")],loc="lower center",bbox_to_anchor=(0.5,-0.005),ncol=2,fontsize=7,frameon=False)
save_rgb(fig, "Figure6.png")
