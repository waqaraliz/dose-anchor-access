from common import *
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

mpl.rc_file_defaults(); apply_figure_style(); mpl.rcParams["savefig.bbox"]="standard"; mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.sf":"Liberation Sans"})
# Figure 5.
# 1. Values are a rule's mean MSE divided by the mean MSE of the vehicle reference (no-change prediction) on the same units, with drug-matched anchors; below 1 = lower error than vehicle.
# 2. a, b: single-cell screen (GSM7056151), 123 labels per query dose (values as in Fig. 3e). c: U2OS screen (GSE176150); bars = mean rule MSE / mean vehicle MSE over three preparations, dots = each preparation's own ratio.
# 3. d: the same values as triangles, one per setting; radius = vehicle-relative error, dashed circle = vehicle; a more equilateral triangle means the three rules agree more closely.
# 4. Spread (under each triangle) = highest / lowest vehicle-relative error among the three rules, endpoint → nearer anchors.
u=pd.read_csv(W/"u2os_vehicle"/"u2os_rules_vehicle.csv")
ORDER=["anchor_mean","concentration_linear","log_linear"]
RL={"anchor_mean":"Anchor\nmean","concentration_linear":"Concentration-\nlinear","log_linear":"Log-\nlinear"}
RS={"anchor_mean":"Anchor mean","concentration_linear":"Conc.-linear","log_linear":"Log-linear"}
sc=lambda q: {r:(float(bs[(bs.query_uM==q)&(bs.rule==r)].end_over_veh.iloc[0]),float(bs[(bs.query_uM==q)&(bs.rule==r)].near_over_veh.iloc[0])) for r in RULES}
g=u.groupby("rule")
u2={r:(g.get_group(r).endpoint_mse.mean()/g.get_group(r).vehicle_mse.mean(), g.get_group(r).nearest_mse.mean()/g.get_group(r).vehicle_mse.mean()) for r in RULES}
u2p={r:(list(g.get_group(r).end_over_veh),list(g.get_group(r).near_over_veh)) for r in RULES}
SET=[("Single-cell screen, 0.1 µM",sc(0.1),None),("Single-cell screen, 1 µM",sc(1.0),None),("U2OS screen",u2,u2p)]
fig=plt.figure(figsize=(7.09,5.37))
def head(x,y,l,t):
    fig.text(x,y,l,fontsize=10,fontweight="bold",va="top",color=INK)
    fig.text(x+0.035,y,t,fontsize=8.5,fontweight="bold",va="top",color=INK)
# ---- a-c grouped bars
X0=[0.075,0.395,0.715]; bw=0.36; AW=0.255
for k,(name,vals,prep) in enumerate(SET):
    ax=fig.add_axes([X0[k],0.6036,AW,0.3160]); head(X0[k]-(0.065 if k==0 else 0.052),0.9839,"abc"[k],name)
    for i,r in enumerate(ORDER):
        e,n=vals[r]
        for dx,v,fc,ec,hat in ((-bw/2,e,BF,BRN,None),(bw/2,n,TF,TEAL,None)):
            ax.bar(i+dx,v,width=bw,color=fc,edgecolor=ec,lw=0.8,zorder=2)
            top=max([v]+(prep[r][0 if dx<0 else 1] if prep else []))
            ax.text(i+dx,top+(0.06 if prep else 0.025),f"{v:.2f}",ha="center",va="bottom",fontsize=6.3,fontweight="bold",color=INK,zorder=4)
        if prep:
            rng=np.array([-0.07,0,0.07])
            ax.scatter(i-bw/2+rng,prep[r][0],s=7,color=BRN,edgecolor="white",lw=0.4,zorder=3)
            ax.scatter(i+bw/2+rng,prep[r][1],s=7,color=TEAL,edgecolor="white",lw=0.4,zorder=3)
    ax.axhline(1,color=REF,lw=0.9,ls="--",zorder=1)
    ax.set_xlim(-0.6,2.62); ax.set_ylim(0,1.42); ax.set_yticks([0,0.25,0.5,0.75,1,1.25])
    ax.set_xticks(range(3)); ax.set_xticklabels([RL[r] for r in ORDER],fontsize=6.8,linespacing=1.0); ax.tick_params(axis="x",length=0)
    ax.yaxis.grid(True,color=GRID,lw=0.6,zorder=0); ax.set_axisbelow(True)
    if k==0: ax.set_ylabel("Mean MSE relative to vehicle")
fig.legend(handles=[Patch(fc=BF,ec=BRN,lw=0.8,label="Endpoint anchors"),Patch(fc=TF,ec=TEAL,lw=0.8,label="Nearer anchors"),
                    Line2D([],[],ls="",marker="o",ms=3.2,color=GREY,label="Each U2OS preparation"),Line2D([],[],color=REF,lw=0.9,ls="--",label="Vehicle reference")],
           loc="center",bbox_to_anchor=(0.5,0.5065),ncol=4,fontsize=7,frameon=False,columnspacing=1.8,handletextpad=0.5)
# ---- d radar: one triangle per setting, under its bar panel; an equilateral triangle means the three rules agree
head(0.01,0.4509,"d","Rules agree more closely with nearer anchors")
th=np.array([0,2*np.pi/3,4*np.pi/3]); tc=np.linspace(0,2*np.pi,200)
for s,(name,vals,_) in enumerate(SET):
    cx=(0.19,0.5,0.81)[s]; R=fig.add_axes([cx-0.11,0.0599,0.22,0.3214],projection="polar"); R.set_theta_offset(np.pi/2); R.set_theta_direction(-1)
    R.plot(tc,np.ones_like(tc),color=REF,lw=0.9,ls="--",zorder=1)
    for side,c,fc in ((0,BRN,BF),(1,TEAL,TF)):
        v=[vals[r][side] for r in ORDER]; tt=np.r_[th,th[0]]; vv=np.r_[v,v[0]]
        R.fill(tt,vv,color=fc,alpha=0.55,zorder=2); R.plot(tt,vv,color=c,lw=1.3,zorder=3); R.scatter(th,v,s=12,color=c,zorder=4)
    R.set_ylim(0,1.25); R.set_yticks([0.25,0.5,0.75]); R.set_yticklabels(["","0.5",""],fontsize=5.8,color=GREY); R.set_rlabel_position(60); R.text(np.deg2rad(60),1.0,"1",fontsize=5.8,color=GREY,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=0.4)); R.set_xlim(0,2*np.pi)
    R.set_xticks(th); R.set_xticklabels([])
    # axis labels placed just outside the outer ring; side labels grow outward so they never cross it
    for t_,lab_,ha_,va_,r_ in ((th[0],"Anchor mean","center","bottom",1.31),(th[1],"Concentration-\nlinear","left","top",1.27),(th[2],"Log-\nlinear","right","top",1.27)):
        R.text(t_,r_,lab_,fontsize=6.4,color=INK,ha=ha_,va=va_,linespacing=1.0,clip_on=False)
    R.grid(color=GRID,lw=0.5); R.spines["polar"].set_color(LIGHT); R.spines["polar"].set_linewidth(0.6)
    sp=[max(v)/min(v) for v in ([vals[r][0] for r in ORDER],[vals[r][1] for r in ORDER])]
    fig.text(cx,0.0495,name,fontsize=7,fontweight="bold",color=INK,ha="center",va="center")
    fig.text(cx-0.016,0.0189,"Spread",fontsize=6.8,color=GREY,ha="right",va="center")
    fig.text(cx-0.01,0.0189,f"{sp[0]:.1f}×",fontsize=6.8,fontweight="bold",color=BRN,ha="left",va="center")
    fig.text(cx+0.032,0.0189,"→",fontsize=6.8,color=GREY,ha="center",va="center")
    fig.text(cx+0.045,0.0189,f"{sp[1]:.1f}×",fontsize=6.8,fontweight="bold",color=TEAL,ha="left",va="center")
save_rgb(fig, "Figure5.png")
