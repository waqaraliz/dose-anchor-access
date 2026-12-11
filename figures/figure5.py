from common import *
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
TEAL="#126B67"; BRN="#9B4F1E"; GREY="#7A8587"; INK="#1F2A30"
TF="#9FD3CB"; BF="#E8BE98"   # pastel fills, dark edges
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
fig=plt.figure(figsize=(7.09,5.75))
def letter(x,y,l): fig.text(x,y,l,fontsize=10,fontweight="bold",va="top",color=INK)
# ---- a-c grouped bars
X0=[0.075,0.395,0.715]; bw=0.36
for k,(name,vals,prep) in enumerate(SET):
    ax=fig.add_axes([X0[k],0.625,0.265,0.295]); letter(X0[k]-0.065,0.978,"abc"[k])
    ax.set_title(name,fontsize=8,fontweight="bold",color=INK,pad=6,loc="center")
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
    ax.axhline(1,color="#8E9899",lw=0.9,ls="--",zorder=1)
    ax.text(2.62,1.02,"Vehicle",fontsize=6.3,color=GREY,ha="right",va="bottom")
    ax.set_xlim(-0.6,2.62); ax.set_ylim(0,1.42); ax.set_yticks([0,0.25,0.5,0.75,1,1.25])
    ax.set_xticks(range(3)); ax.set_xticklabels([RL[r] for r in ORDER],fontsize=6.8,linespacing=1.0); ax.tick_params(axis="x",length=0)
    ax.yaxis.grid(True,color="#E6EAEA",lw=0.6,zorder=0); ax.set_axisbelow(True)
    if k==0: ax.set_ylabel("Mean MSE relative to vehicle")
fig.legend(handles=[Patch(fc=BF,ec=BRN,lw=0.8,label="Endpoint anchors"),Patch(fc=TF,ec=TEAL,lw=0.8,label="Nearer anchors"),
                    Line2D([],[],ls="",marker="o",ms=3.2,color=GREY,label="Each U2OS preparation"),Line2D([],[],color="#8E9899",lw=0.9,ls="--",label="Vehicle reference")],
           loc="center",bbox_to_anchor=(0.5,0.522),ncol=4,fontsize=7,frameon=False,columnspacing=1.8,handletextpad=0.5)
# ---- d radar: one triangle per setting, under its bar panel; an equilateral triangle means the three rules agree
letter(0.01,0.47,"d"); fig.text(0.045,0.47,"Rules agree more closely with nearer anchors",fontsize=8,fontweight="bold",color=INK,va="top")
th=np.array([0,2*np.pi/3,4*np.pi/3]); tc=np.linspace(0,2*np.pi,200)
for s,(name,vals,_) in enumerate(SET):
    cx=(0.19,0.5,0.81)[s]; R=fig.add_axes([cx-0.11,0.105,0.22,0.3],projection="polar"); R.set_theta_offset(np.pi/2); R.set_theta_direction(-1)
    R.plot(tc,np.ones_like(tc),color="#8E9899",lw=0.9,ls="--",zorder=1)
    for side,c,fc in ((0,BRN,BF),(1,TEAL,TF)):
        v=[vals[r][side] for r in ORDER]; tt=np.r_[th,th[0]]; vv=np.r_[v,v[0]]
        R.fill(tt,vv,color=fc,alpha=0.55,zorder=2); R.plot(tt,vv,color=c,lw=1.3,zorder=3); R.scatter(th,v,s=12,color=c,zorder=4)
    R.set_ylim(0,1.25); R.set_yticks([0.25,0.5,0.75]); R.set_yticklabels(["","0.5",""],fontsize=5.8,color=GREY); R.set_rlabel_position(60); R.text(np.deg2rad(60),1.0,"1",fontsize=5.8,color=GREY,ha="center",va="center",bbox=dict(fc="white",ec="none",pad=0.4)); R.set_xlim(0,2*np.pi)
    R.set_xticks(th); R.set_xticklabels(["Anchor mean","Concentration-\nlinear","Log-\nlinear"],fontsize=6.4,color=INK,linespacing=1.0); R.tick_params(axis="x",pad=7)
    R.grid(color="#DCE2E2",lw=0.5); R.spines["polar"].set_color("#C9D2D0"); R.spines["polar"].set_linewidth(0.6)
    sp=[max(v)/min(v) for v in ([vals[r][0] for r in ORDER],[vals[r][1] for r in ORDER])]
    fig.text(cx,0.052,name,fontsize=7,fontweight="bold",color=INK,ha="center",va="center")
    fig.text(cx-0.016,0.018,"Spread",fontsize=6.8,color=GREY,ha="right",va="center")
    fig.text(cx-0.01,0.018,f"{sp[0]:.1f}×",fontsize=6.8,fontweight="bold",color=BRN,ha="left",va="center")
    fig.text(cx+0.032,0.018,"→",fontsize=6.8,color=GREY,ha="center",va="center")
    fig.text(cx+0.045,0.018,f"{sp[1]:.1f}×",fontsize=6.8,fontweight="bold",color=TEAL,ha="left",va="center")
save_rgb(fig, "Figure5.png")
