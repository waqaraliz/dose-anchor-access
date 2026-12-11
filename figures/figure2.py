from common import *
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
TEAL="#126B67"; BRN="#9B4F1E"; GREY="#7A8587"; INK="#1F2A30"; LIGHT="#C9D2D0"
mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"]="standard"; mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.sf":"Liberation Sans"})
# Figure 2.
# 1. Panel a: measured dose grids of the single-cell screen (GSM7056151; 0.01-10 µM, tenfold) and the U2OS screen (GSE176150; 8 doses 0.00318-10 µM, about 3.2-fold), with one example query and the anchor doses each policy gives the reference.
# 2. Panel b (illustration, not data): concentration-linear interpolation on a linear concentration axis from the nearer anchors (a, b) or the endpoint anchors (L, H); brackets show the gap between the interpolated and the measured value at the query q.
# 3. Panel c: mean MSE per U2OS preparation as bars, endpoint (brown) and nearer (teal) anchors, for same-drug anchors and anchors pooled from the 13 other drugs (14 drugs x 6 held-out doses, concentration-linear rule); other-drug means derived from the stored matched/other ratios, which they reproduce exactly. Brackets: % change in mean MSE, nearer vs endpoint; hatched = other-drug anchors.
# 4. Panel d: bars = geometric mean over the three preparations of each drug's nearer/endpoint mean-MSE ratio, drawn from 1 on a log scale; symbols = each preparation (filled = ratio below 1); drugs ordered by the geometric mean.
fig=plt.figure(figsize=(7.09,9.3))
def title(y,letter,text):
    fig.text(0.02,y,letter,fontsize=10,fontweight="bold",va="top",color=INK); fig.text(0.055,y,text,fontsize=9,fontweight="bold",va="top",color=INK)
# a
title(0.992,"a","Dose grids and anchor policies")
ax=fig.add_axes([0.27,0.815,0.70,0.135])
u=np.geomspace(0.00318,10,8); sc=np.array([0.01,0.1,1,10])
def bracket(x0,x1,y,c,ls):
    ax.plot([x0,x1],[y,y],color=c,lw=1.8,ls=ls); ax.plot([x0,x0],[y-0.12,y+0.12],color=c,lw=1.8); ax.plot([x1,x1],[y-0.12,y+0.12],color=c,lw=1.8)
def block(y0,doses,q,near,name,acc):
    ax.plot([doses[0],doses[-1]],[y0,y0],color=LIGHT,lw=1.2,zorder=0)
    ax.plot(doses,[y0]*len(doses),"o",color="#5B666B",ms=3.6,zorder=2)
    ax.plot(q,y0,"D",color=INK,ms=6.5,zorder=3)
    bracket(near[0],near[1],y0-0.55,TEAL,"-"); bracket(doses[0],doses[-1],y0-1.05,BRN,(0,(4,2.5)))
    ax.axvline(q,ymin=0,ymax=1,color="#9AA4A6",lw=0.6,ls=":",zorder=-1) if False else ax.plot([q,q],[y0-1.2,y0],color="#9AA4A6",lw=0.6,ls=":",zorder=-1)
    T=ax.get_yaxis_transform()
    ax.text(-0.36,y0+0.13,name,transform=T,fontsize=8,fontweight="bold",va="center",color=INK)
    ax.text(-0.36,y0-0.17,acc,transform=T,fontsize=6.8,va="center",color=GREY)
    ax.text(-0.33,y0-0.55,"Nearer anchors",transform=T,fontsize=7.5,va="center",color=TEAL)
    ax.text(-0.33,y0-1.05,"Endpoint anchors",transform=T,fontsize=7.5,va="center",color=BRN)
block(3.0,sc,0.1,(0.01,1),"Single-cell screen","4 doses, 10-fold spacing")
block(1.25,u,u[3],(u[2],u[4]),"U2OS screen","8 doses, 3.2-fold spacing")
for x in (0.01,0.1,1,10): ax.axvline(x,color="#EEF1F0",lw=0.8,zorder=-2)
ax.set_xscale("log"); ax.set_xlim(0.0026,12.5); ax.set_ylim(-0.05,3.4); ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_xticks([0.01,0.1,1,10]); ax.set_xticklabels(["0.01","0.1","1","10"]); ax.minorticks_off(); ax.set_xlabel("Concentration (µM, log scale)")
ax.legend(handles=[Line2D([],[],marker="o",ls="",color="#5B666B",ms=3.6,label="Measured dose"),Line2D([],[],marker="D",ls="",color=INK,ms=5.5,label="Held-out query dose")],
          loc="lower right",bbox_to_anchor=(1.0,0.98),ncol=2,fontsize=7,handletextpad=0.3,columnspacing=1.2)
# b
title(0.752,"b","Interpolation from nearer and endpoint anchors (schematic)")
X={"L":0.5,"a":2.4,"q":3.9,"b":5.0,"H":7.6}; Y={"L":0.15,"a":0.33,"q":0.84,"b":0.86,"H":0.92}
def interp(lo,hi): w=(X["q"]-X[lo])/(X[hi]-X[lo]); return (1-w)*Y[lo]+w*Y[hi]
for k,(lo,hi,c,ls,name) in enumerate((("a","b",TEAL,"-","Nearer anchors"),("L","H",BRN,(0,(4,2.5)),"Endpoint anchors"))):
    bx=fig.add_axes([0.1+k*0.46,0.595,0.39,0.12])
    for key in X:
        if key=="q": continue
        used=key in (lo,hi); bx.plot(X[key],Y[key],"o",color=c if used else "#B8C0C2",ms=5 if used else 3.8,zorder=3)
    bx.plot([X[lo],X[hi]],[Y[lo],Y[hi]],color=c,lw=1.8,ls=ls,zorder=2)
    yp=interp(lo,hi); bx.plot(X["q"],yp,"o",mfc="white",mec=c,mew=1.6,ms=6,zorder=4)
    bx.plot(X["q"],Y["q"],"D",color=INK,ms=6,zorder=5)
    bx.plot([X["q"]]*2,[0,1.0],color="#9AA4A6",lw=0.7,ls=":",zorder=0)
    xe=X["q"]-0.3; bx.plot([xe,xe],[yp,Y["q"]],color=c,lw=1.2); bx.plot([xe,xe+0.09],[yp,yp],color=c,lw=1.2); bx.plot([xe,xe+0.09],[Y["q"]]*2,color=c,lw=1.2)
    bx.text(xe-0.12,(yp+Y["q"])/2,"Error",fontsize=7,color=c,va="center",ha="right")
    bx.set_xlim(0,8.1); bx.set_ylim(0,1.02); bx.set_yticks([])
    bx.set_xticks(list(X.values())); bx.set_xticklabels(["$L$","$a$","$q$","$b$","$H$"])
    bx.set_title(name,loc="left",fontsize=8,color=c,fontweight="bold")
    bx.set_xlabel("Concentration",fontsize=7.5)
    if k==0: bx.set_ylabel("Response",fontsize=7.5)
fig.legend(handles=[Line2D([],[],marker="D",ls="",color=INK,ms=5,label="Measured response at query"),Line2D([],[],marker="o",ls="",mfc="white",mec=INK,mew=1.3,ms=5.5,label="Interpolated response")],
           loc="upper center",bbox_to_anchor=(0.53,0.556),ncol=2,fontsize=7,handletextpad=0.3,columnspacing=1.2)
# c  (grouped bars, Figure 5 style)
TF="#9FD3CB"; BF="#E8BE98"
title(0.515,"c","U2OS: nearer anchors reduced error by 62–71% only when drug-matched")
cx=fig.add_axes([0.1,0.36,0.59,0.125])
dd_=prep[["batch","nearest_mean_mse","endpoints_mean_mse"]].merge(refs[["batch","matched_over_other_nearest","matched_over_other_endpoints"]],on="batch")
bw=0.19; gx=np.arange(3)*1.0
for k,(_,r) in enumerate(dd_.iterrows()):
    vals=[("dm","e",r.endpoints_mean_mse),("dm","n",r.nearest_mean_mse),
          ("od","e",r.endpoints_mean_mse/r.matched_over_other_endpoints),("od","n",r.nearest_mean_mse/r.matched_over_other_nearest)]
    xs=gx[k]+np.array([-1.5,-0.5,0.62,1.62])*bw
    for x,(src,pol,v) in zip(xs,vals):
        v*=1e9; fc=BF if pol=="e" else TF; ec=BRN if pol=="e" else TEAL
        cx.bar(x,v,width=bw*0.95,color=fc,edgecolor=ec,lw=0.8,hatch="////" if src=="od" else None,zorder=2)
        cx.text(x,v+0.08,f"{v:.1f}",ha="center",va="bottom",fontsize=6.4,fontweight="bold",color=INK,zorder=4)
    for (a_,b_),c,bold in (((0,1),TEAL,True),((2,3),GREY,False)):
        e_=vals[a_][2]*1e9; n_=vals[b_][2]*1e9; pc=100*(n_/e_-1); top=max(e_,n_)+0.95
        cx.plot([xs[a_],xs[a_],xs[b_],xs[b_]],[top-0.15,top,top,top-0.15],color=c,lw=0.8)
        cx.text((xs[a_]+xs[b_])/2,top+0.07,(f"{pc:+.0f}%" if abs(pc)>=10 else f"{pc:+.1f}%").replace("-","−"),ha="center",va="bottom",fontsize=6.8,color=c,fontweight="bold" if bold else "normal")
cx.set_xticks(gx); cx.set_xticklabels([f"Preparation {b}" for b in (1,2,3)]); cx.tick_params(axis="x",length=0)
cx.set_xlim(-0.55,2.55); cx.set_ylim(0,7.8); cx.set_yticks([0,2,4,6]); cx.set_ylabel(r"Mean MSE ($\times10^{-9}$)")
cx.yaxis.grid(True,color="#E6EAEA",lw=0.6,zorder=0); cx.set_axisbelow(True)
fig.legend(handles=[Patch(fc=BF,ec=BRN,lw=0.8,label="Endpoint anchors"),Patch(fc=TF,ec=TEAL,lw=0.8,label="Nearer anchors"),
                    Patch(fc="white",ec=INK,lw=0.8,label="Drug-matched anchors"),Patch(fc="white",ec=INK,lw=0.8,hatch="////",label="Other-drug anchors")],
           loc="center left",bbox_to_anchor=(0.745,0.425),ncol=1,fontsize=7,frameon=False,handlelength=1.8,handleheight=1.1,labelspacing=0.7)
fig.text(0.752,0.365,"Bracket: change in mean MSE,\nnearer vs endpoint anchors",fontsize=6.4,color=GREY,va="bottom",linespacing=1.2)
# d  (diverging bars per drug, Figure 5 style)
nimp=int((drugs.nearest_over_endpoint<1).sum())
title(0.305,"d",f"U2OS: error was lower with nearer anchors for {nimp} of 42 drug–preparation pairs")
M=drugs.pivot(index="drug_label",columns="batch",values="nearest_over_endpoint")
gm=np.exp(np.log(M).mean(axis=1)); order=list(gm.sort_values().index)
dd=fig.add_axes([0.2,0.045,0.54,0.225])
SH={1:"o",2:"^",3:"s"}
for i,dname in enumerate(order):
    g_=gm[dname]; lo=min(g_,1); w=abs(1-g_) if g_<1 else g_-1
    dd.barh(i,(1-g_) if g_<1 else (g_-1),left=lo,height=0.66,color=TF if g_<1 else BF,edgecolor=TEAL if g_<1 else BRN,lw=0.8,zorder=2)
    for b in (1,2,3):
        v=M.loc[dname,b]; dd.plot(v,i,SH[b],ms=3.3,color=INK if v<1 else "white",mec=INK,mew=0.7,alpha=0.85,zorder=3)
    xt=min(g_,M.loc[dname].min())/1.13 if g_<1 else max(g_,M.loc[dname].max())*1.13
    dd.text(xt,i,f"{g_:.2f}",ha="right" if g_<1 else "left",va="center",fontsize=6.5,fontweight="bold",color=TEAL if g_<1 else BRN)
dd.axvline(1,color="#8E9899",lw=0.9,ls="--",zorder=1)
dd.set_xscale("log"); dd.set_xlim(0.03,2.6); dd.set_xticks([0.05,0.1,0.25,0.5,1,2]); dd.set_xticklabels(["0.05","0.1","0.25","0.5","1","2"]); dd.minorticks_off()
dd.set_yticks(range(len(order))); dd.set_yticklabels([r"($\it{S}$)-Crizotinib" if o=="(S)-Crizotinib" else o for o in order]); dd.set_ylim(len(order)-0.5,-0.7); dd.tick_params(axis="y",length=0); dd.spines["left"].set_visible(False)
dd.xaxis.grid(True,color="#EEF1F1",lw=0.6,zorder=0); dd.set_axisbelow(True)
dd.set_xlabel("Mean MSE ratio, nearer/endpoint (log scale)")
dd.text(1,-0.75,"Equal error",fontsize=6.6,color=GREY,ha="center",va="bottom")
fig.legend(handles=[Patch(fc=TF,ec=TEAL,lw=0.8,label="Lower with nearer anchors"),Patch(fc=BF,ec=BRN,lw=0.8,label="Higher with nearer anchors")]+
           [Line2D([],[],marker=SH[b],ls="",color=INK,ms=3.8,label=f"Preparation {b}") for b in (1,2,3)],
           loc="center left",bbox_to_anchor=(0.745,0.15),ncol=1,fontsize=6.6,frameon=False,handlelength=1.6,handleheight=1.0,labelspacing=0.8)
fig.text(0.752,0.215,"Bar: geometric mean\nover preparations\nSymbols: each preparation;\nopen = higher error",fontsize=6.4,color=GREY,va="bottom",linespacing=1.2)
save_rgb(fig, "Figure2.png")
