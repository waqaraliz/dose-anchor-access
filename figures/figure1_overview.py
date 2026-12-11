from common import *
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
TEAL="#126B67"; BRN="#9B4F1E"; GREY="#7A8587"; INK="#1F2A30"; LIGHT="#C9D2D0"; SL="#3C4A57"
mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"]="standard"; mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold"})
# Figure 1.
# 1. Schematic (not data) of the study: the two public screens and their dose series (single-cell GSE225775: 3 glioblastoma lines, 22 drugs, vehicle + 4 doses; U2OS GSE176150: 14 drugs, vehicle + 8 doses, 3 preparations), the held-out-dose interpolation task, the three comparisons and the readouts.
# 2. Profile glyphs and the ratio axis in d are illustrative, not measured values; each card shows the single input that changes.
dose_cm=LinearSegmentedColormap.from_list("dose",["#EEF1F3",SL])
fig=plt.figure(figsize=(7.09,4.45))
def title(x,y,letter,text):
    fig.text(x,y,letter,fontsize=10,fontweight="bold",va="top",color=INK); fig.text(x+0.03,y,text,fontsize=9,fontweight="bold",va="top",color=INK)
def card(ax,x,y,w,h,ec="#D5DCDB",fc="white",lw=0.8):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.02,rounding_size=0.25",fc=fc,ec=ec,lw=lw,zorder=0))
def arrow(ax,x0,y0,x1,y1,c=GREY,lw=1.1):
    ax.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle="-|>",mutation_scale=9,color=c,lw=lw,zorder=5))
base=np.array([0.55,0.25,0.8,0.4,0.65,0.3,0.7]); resp=np.array([-0.35,0.45,-0.45,0.4,-0.3,0.45,-0.35])
prof=lambda t: np.clip(base+resp/(1+np.exp(-(t-0.45)*9)),0.08,1.0)
def glyph(ax,x,y,t,w=0.62,h=1.0,c=SL,alpha=1,outline=None,ls="-"):
    v=prof(t); bw=w/len(v)
    for i,vi in enumerate(v): ax.add_patch(Rectangle((x+i*bw,y),bw*0.78,vi*h,fc=c,ec="none",alpha=alpha,zorder=3))
    if outline: ax.add_patch(Rectangle((x-0.08,y-0.1),w+0.12,h+0.2,fc="none",ec=outline,lw=1.3,ls=ls,zorder=4))
# ---------------- a: data
title(0.015,0.9865,"a","Two public drug screens with measured dose series")
A=fig.add_axes([0.01,0.4382,0.47,0.4944]); A.set_xlim(0,10); A.set_ylim(0,10); A.axis("off")
rng=np.random.default_rng(3)
card(A,0.15,5.25,9.7,4.55); A.text(0.45,9.35,"Single-cell screen",fontsize=8,fontweight="bold",color=INK,va="center")
A.text(0.45,8.7,"GSM7056151 (GSE225775) · 3 glioblastoma lines · 22 drugs",fontsize=6.8,color=GREY,va="center")
labs=["0","0.01","0.1","1","10"]
for i,l in enumerate(labs):
    cx=0.95+i*1.25; A.add_patch(Circle((cx,7.0),0.5,fc=dose_cm(i/4*0.9),ec=SL,lw=0.6,zorder=2))
    for _ in range(5):
        p=rng.uniform(-0.28,0.28,2); A.add_patch(Circle((cx+p[0],7.0+p[1]),0.08,fc="white",ec=SL,lw=0.4,zorder=3))
    A.text(cx,6.15,l,fontsize=6.5,ha="center",color=INK)
A.text(0.95,5.6,"vehicle",fontsize=6.3,ha="center",color=GREY); A.text(4.1,5.6,"dose (µM), tenfold steps",fontsize=6.3,ha="center",color=GREY)
card(A,0.15,0.2,9.7,4.75); A.text(0.45,4.5,"U2OS screen (DRUG-seq)",fontsize=8,fontweight="bold",color=INK,va="center")
A.text(0.45,3.85,"GSE176150 · 14 drugs · 3 culture preparations",fontsize=6.8,color=GREY,va="center")
for r in range(3):
    A.text(0.45,2.95-r*0.78,f"Prep. {r+1}",fontsize=6.3,color=INK,va="center")
    for j in range(9):
        A.add_patch(Rectangle((1.55+j*0.6,2.68-r*0.78),0.5,0.5,fc=dose_cm(j/8*0.9),ec=SL,lw=0.5,zorder=2))
A.text(1.8,0.55,"vehicle",fontsize=6.3,ha="center",color=GREY); A.text(4.75,0.55,"8 doses, 0.0032–10 µM, ~3.2-fold steps",fontsize=6.3,ha="center",color=GREY)
for yy in (7.0,2.3):
    arrow(A,7.35,yy,8.05,yy)
    for j in range(5): glyph(A,8.2,yy-0.75+j*0.0,0.2*j,w=0.0,h=0.0)
    hm=fig.add_axes([0.01+0.47*0.815,0.4382+0.4944*(yy-1.0)/10,0.47*0.15,0.4944*0.2]); M=np.array([prof(t) for t in np.linspace(0,1,9 if yy<5 else 5)]).T
    hm.imshow(M,cmap=LinearSegmentedColormap.from_list("p",["white",SL]),aspect="auto"); hm.set_xticks([]); hm.set_yticks([])
    for s in hm.spines.values(): s.set_color(LIGHT)
A.text(8.95,8.15,"RNA profiles",fontsize=6.5,ha="center",color=INK); A.text(8.95,5.6,"genes × doses",fontsize=6,ha="center",color=GREY)
# ---------------- b: task
title(0.505,0.9865,"b","Benchmark task: predict a held-out dose")
B=fig.add_axes([0.5,0.4382,0.49,0.4944]); B.set_xlim(0,10); B.set_ylim(0,10); B.axis("off")
xs=np.linspace(0.6,9.0,8); B.plot([xs[0]-0.2,xs[-1]+0.75],[6.35,6.35],color=LIGHT,lw=1.2,zorder=1)
q=3
for i,x in enumerate(xs):
    B.plot(x+0.31,6.35,"o",color=SL if i!=q else "white",mec=SL,ms=4,zorder=2)
    if i==q: glyph(B,x,6.95,i/7,c=LIGHT,outline=INK,ls=(0,(2,1.5)))
    else: glyph(B,x,6.95,i/7,alpha=0.9,outline=TEAL if i in (2,4) else (BRN if i in (0,7) else None))
B.text(xs[q]+0.31,8.4,"held-out\nquery",fontsize=6.5,ha="center",va="bottom",color=INK)
B.text(xs[0]+0.31,8.4,"endpoint",fontsize=6.5,ha="center",va="bottom",color=BRN); B.text(xs[7]+0.31,8.4,"endpoint",fontsize=6.5,ha="center",va="bottom",color=BRN)
B.text((xs[2]+xs[4])/2+0.31,5.6,"nearer anchors",fontsize=6.5,ha="center",color=TEAL)
B.text(4.9,4.9,"measured doses (log scale)",fontsize=6.3,ha="center",color=GREY)
# flow rows
for k,(c,lab,t_pred,err) in enumerate(((TEAL,"Nearer anchors",q/7-0.03,"small error"),(BRN,"Endpoint anchors",0.5*(0)+0.5*1-0.12,"large error"))):
    y=3.05-k*1.95
    card(B,0.15,y-0.72,9.7,1.5,ec=c,lw=0.9)
    B.text(0.45,y,lab,fontsize=7,color=c,fontweight="bold",va="center")
    arrow(B,3.02,y,3.55,y); B.add_patch(FancyBboxPatch((3.62,y-0.42),1.62,0.84,boxstyle="round,pad=0.02,rounding_size=0.15",fc="#F3F5F5",ec=LIGHT,lw=0.7))
    B.text(4.43,y,"fixed rule",fontsize=6.6,ha="center",va="center",color=INK)
    arrow(B,5.3,y,5.8,y); glyph(B,5.9,y-0.5,t_pred,c=c,h=1.0)
    B.text(6.83,y,"vs",fontsize=6.6,ha="center",va="center",color=GREY); glyph(B,7.12,y-0.5,q/7,c=SL,h=1.0)
    B.text(8.95,y,f"MSE\n{err}",fontsize=6.4,ha="center",va="center",color=c,linespacing=1.15)
B.text(4.17,-0.35,"rules: anchor mean · concentration-linear · log-linear",fontsize=6.2,ha="center",color=GREY)
# ---------------- c: comparisons
TY=0.3775; AY,AH=0.0225,0.3258
title(0.015,TY,"c","Three comparisons, each changing one input")
C=fig.add_axes([0.01,AY,0.62,AH]); C.set_xlim(0,15); C.set_ylim(0,10); C.axis("off")
HY,SY,RY=8.75,7.6,6.75   # shared header, subtitle and rule heights for c and d
cards=[("Anchor policy","Nearer vs endpoint anchors"),("Anchor source","Drug-matched vs other-drug"),("Baseline","Rule vs vehicle profile")]
for i,(h1,h2) in enumerate(cards):
    x0=0.2+i*5.0; card(C,x0,0.3,4.6,9.4)
    C.text(x0+2.3,HY,h1,fontsize=7.8,fontweight="bold",ha="center",va="center",color=INK); C.text(x0+2.3,SY,h2,fontsize=6.8,ha="center",va="center",color=INK)
    C.plot([x0+0.5,x0+4.1],[RY,RY],color="#E3E8E7",lw=0.8)
    if i==0:
        xx=np.linspace(x0+0.45,x0+4.15,6); y=4.1
        C.plot([xx[0],xx[-1]],[y,y],color=LIGHT,lw=1.3)
        for j_,x in enumerate(xx): C.plot(x,y,"o",ms=5,color="white" if j_==2 else SL,mec=SL,mew=1.1,zorder=3)
        C.plot([xx[1],xx[1],xx[3],xx[3]],[y+0.45,y+1.0,y+1.0,y+0.45],color=TEAL,lw=1.9)
        C.plot([xx[0],xx[0],xx[-1],xx[-1]],[y-0.45,y-1.0,y-1.0,y-0.45],color=BRN,lw=1.9,ls=(0,(3,2)))
        C.text(xx[2],y+1.55,"nearer",fontsize=6.5,ha="center",va="center",color=TEAL); C.text(xx[2],y-1.6,"endpoint",fontsize=6.5,ha="center",va="center",color=BRN)
        C.plot(x0+1.0,1.0,"o",ms=4.3,color="white",mec=SL,mew=1); C.text(x0+1.3,1.0,"held-out query dose",fontsize=6.3,va="center",color=INK)
    if i==1:
        glyph(C,x0+0.55,2.25,0.6,c=SL,w=1.5,h=3.7); C.text(x0+1.3,1.85,"same drug",fontsize=6.5,ha="center",color=INK,va="top")
        for k in range(3): glyph(C,x0+2.45+k*0.5,2.25,0.15+0.3*k,c=GREY,w=0.45,h=3.7)
        C.text(x0+3.3,1.85,"other drugs\n(pooled)",fontsize=6.5,ha="center",color=INK,va="top")
    if i==2:
        glyph(C,x0+0.55,2.25,0.55,c=SL,w=1.5,h=3.7); C.text(x0+1.3,1.85,"rule\nprediction",fontsize=6.5,ha="center",color=INK,va="top")
        glyph(C,x0+2.55,2.25,0.0,c=LIGHT,w=1.5,h=3.7); C.text(x0+3.3,1.85,"vehicle\n(no change)",fontsize=6.5,ha="center",color=INK,va="top")
# ---------------- d: readout (header, subtitle and rule at the same heights as the c cards)
title(0.655,TY,"d","Readout")
D=fig.add_axes([0.65,AY,0.34,AH]); D.set_xlim(0,10); D.set_ylim(0,10); D.axis("off"); card(D,0.2,0.3,9.6,9.4)
D.text(5,HY,"Error ratio",fontsize=7.8,fontweight="bold",ha="center",va="center",color=INK)
D.text(5,SY,r"mean MSE$_A$ / mean MSE$_B$",fontsize=6.8,ha="center",va="center",color=INK)
D.plot([0.9,9.1],[RY,RY],color="#E3E8E7",lw=0.8)
ax0,ax1,yb=1.0,9.0,4.95
D.plot([ax0,ax1],[yb,yb],color=INK,lw=0.8); D.plot([5,5],[yb-0.1,yb+1.25],color="#9AA4A6",lw=0.9,ls="--")
for x,l in ((ax0+0.2,"0.25"),(5,"1"),(ax1-0.2,"4")): D.plot([x,x],[yb,yb-0.18],color=INK,lw=0.8); D.text(x,yb-0.65,l,fontsize=6.2,ha="center",va="center",color=INK)
D.plot(2.6,yb+0.5,"o",color=TEAL,ms=5.5); D.plot(5.35,yb+0.5,"o",color=GREY,ms=4.5)
D.text(2.6,yb+1.3,"A better",fontsize=6.3,ha="center",va="center",color=TEAL); D.text(7.4,yb+1.3,"B better",fontsize=6.3,ha="center",va="center",color=GREY)
rowsd=[("Single-cell","95% CI from resampling whole drugs"),("U2OS","3 culture preparations; exact sign test")]
for k,(h,l1) in enumerate(rowsd):
    y=3.2-k*1.55; D.text(0.8,y,h,fontsize=7.0,fontweight="bold",color=INK,va="center"); D.text(0.8,y-0.7,l1,fontsize=6.3,color=INK,va="center")
save_rgb(fig, "Figure1.png")
