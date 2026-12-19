"""Field illustrations and matched measurements. Raw science pixels stay cached."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from catalogues import np,pd,read,save,HERE,CACHE
from models import curve
from images import path
from paired_stress import inputs,pairs
from axis_test import observations,projected

NAVY="#122D42"
GREY="#485C69"
GRID="#DCE4E8"
BLUE="#13679B"
AMBER="#B94C19"
GREEN="#007567"
GOLD="#FFCC66"
MINT="#73F0E5"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":NAVY,
    "axes.labelcolor":NAVY,"xtick.color":GREY,"ytick.color":GREY,"axes.edgecolor":GRID,
    "axes.titlecolor":NAVY,"axes.titleweight":"bold","axes.titlesize":11,
    "axes.spines.top":False,"axes.spines.right":False,"axes.axisbelow":True,
    "xtick.labelsize":9,"ytick.labelsize":9,"figure.facecolor":"white"})


def finish(fig,tag):
    fig.savefig(HERE/(tag+".png"),dpi=155,facecolor="white")
    plt.close(fig)


def field(ax,k,mark=False):
    a=next(read("image_inventory").query("source_id==@k").itertuples())
    with np.load(path(a)) as z:
        m=json.loads(str(z["meta"]))
        raw=z["data"]
    yy,xx=np.mgrid[:raw.shape[0]+1,:raw.shape[1]+1]-.5
    u,v=(np.asarray(m["jac"])@np.array([xx-m["x"],yy-m["y"]]).reshape(2,-1)).reshape(2,*xx.shape)
    image=np.arcsinh((raw-1.5)/2)
    ax.pcolormesh(u,v,image,cmap="magma",vmin=0,vmax=4.8,rasterized=True,shading="flat")
    ax.set(xlim=(1.8,-1.8),ylim=(-1.8,1.8),xticks=[],yticks=[],aspect="equal")
    ax.plot([1.57,.57],[-1.49,-1.49],lw=1.8,c="white")
    ax.text(1.09,-1.31,"1″",ha="center",c="white",fontsize=8,fontweight="bold")
    if mark:
        a2=read("sky_axes").query("source_id==@k").iloc[0]
        x=np.cos(np.deg2rad(a.dec))*3600*(np.array([a2.ra,a2.other_ra])-a.ra)
        y=3600*(np.array([a2.dec,a2.other_dec])-a.dec)
        ax.plot(x,y,color=GOLD,lw=1.05,ls="--")
        for i in [0,1]:
            ax.add_patch(Circle((x[i],y[i]),.18,fill=False,lw=1.2,ec=[MINT,GOLD][i]))
    else:
        for side in [-1,1]:
            ax.plot([side*.24,side*.49],[0,0],lw=1.25,color=MINT)
            ax.plot([0,0],[side*.24,side*.49],lw=1.25,color=MINT)
    for s in ax.spines.values():
        s.set_visible(False)


def header(f,title,subtitle):
    f.text(.055,.952,title,fontsize=18,fontweight="bold",va="top")
    f.text(.055,.908,subtitle,fontsize=10.5,color=GREY,va="top")


def examples():
    s=inputs()
    allpairs=pairs(s)
    t=read("target_models")
    chosen=[("4658165604849792384","Median candidate"),
            ("4657979787352941312","Largest rise in field"),
            ("4658176187589367680","Known binary")]
    f=plt.figure(figsize=(11.4,9.35))
    grid=f.add_gridspec(3,3,left=.052,right=.963,top=.79,bottom=.16,
                        width_ratios=[1,2.05,2.05],hspace=.44,wspace=.22)
    header(f,"What changes when Gaia’s team reprocesses the same visits?",
           "Each row follows one star. Both plots use exactly the same visits and the same predicted orbit.")
    for i,(k,label) in enumerate(chosen):
        x=allpairs[allpairs.source_id==k]
        a=next(t[t.source_id==k].itertuples())
        q=s[s.source_id==k].iloc[0]
        pic=f.add_subplot(grid[i,0])
        field(pic,k)
        pic.set_title(label,pad=8)
        pic.set_xlabel(k,fontsize=8)
        p=np.arange(4096)/4096
        m=curve(a,p)
        span=np.ptp(m)
        shift=.5-p[m.argmax()]
        origin=x.model.mean()
        phi=((x.g_transit_time-a.reference_time)*a.frequency+shift)%1
        expected=curve(a,(p-shift)%1)
        errs=[2.5/np.log(10)*x.g_transit_flux_error/x.g_transit_flux,x.sigma]
        for j,(vals,err,beta,colour) in enumerate(zip([x.g_transit_mag,x.g_mag],errs,
                                             [q.coefficient3,q.coefficient4],[BLUE,AMBER])):
            ax=f.add_subplot(grid[i,j+1])
            ax.axhline(0,lw=1,ls=(0,(4,3)),color=GREY)
            ax.plot(p,(expected-origin)/span,color=NAVY,lw=1.5,zorder=2)
            y=(vals-vals.mean())/span
            unc=err/span
            assert max(y+unc)<1.25 and min(y-unc)>-1.25
            ax.errorbar(phi,y,yerr=unc,color=colour,fmt="o",ms=4.0,mec="white",mew=.35,
                        capsize=0,elinewidth=.86,zorder=3,alpha=.88)
            ax.set(xlim=(-.02,1.02),ylim=(1.25,-1.25),xticks=[0,.25,.5,.75,1],
                   yticks=[-1,-.5,0,.5,1])
            ax.grid(axis="y",color=GRID,lw=.55)
            ax.set_title(f"{['Original G (DR3)','Reprocessed G (DR4)'][j]}     {beta:.2f} × model",
                         pad=8,color=colour)
            if j:
                ax.tick_params(labelleft=False)
            if i==2:
                ax.set_xlabel("Fraction of the predicted orbit")
            if not j:
                ax.text(.025,.055,f"{len(x)} visits   ·   {24*q.period:.2f} h   ·   {span:.3f} mag span",
                        transform=ax.transAxes,fontsize=8,color=GREY,
                        bbox=dict(facecolor="white",pad=1,edgecolor="none",alpha=.8))
    f.text(.055,.852,"Brightness relative to each series mean, in units of the full published change. Higher points are brighter.",
           fontsize=10)
    f.text(.055,.087,"Solid curve   Published DR3 model                   Dashed line   Constant brightness                   Bars   Single-visit errors",
           fontsize=9.3,fontweight="bold")
    f.text(.055,.052,"Sky views   Roman F146, north up and east left. The model was fitted to DR3. The second row goes against the overall result.",
           fontsize=9,color=GREY)
    finish(f,"same_visits")


def directions():
    obs=observations()
    q=read("axis_results")
    cases=[("4657976871104540288","Median response"),("4658174886246428544","Strongest response"),
           ("4658271295336846080","Opposite response"),("4658174366515807360","Known binary")]
    f=plt.figure(figsize=(11.5,10.4))
    grid=f.add_gridspec(4,3,left=.045,right=.965,bottom=.14,top=.81,
                        width_ratios=[1,2.05,2.05],wspace=.25,hspace=.51)
    header(f,"When Gaia looks across two stars, does it see extra light?",
           "The coloured rings mark a target and its neighbour in Roman. Their direction sets the prediction before fitting any Gaia trend.")
    f.text(.055,.856,"Left end of each plot   Stars line up in the scan measurement and can blend.       Right end   They are easiest to separate.",
           fontsize=9.7,fontweight="bold")
    limits=[0.]
    axes=[]
    for i,(k,label) in enumerate(cases):
        a=q[q.source_id==k].iloc[0]
        pic=f.add_subplot(grid[i,0])
        field(pic,k,True)
        pic.set_title(label,pad=6,fontsize=10)
        pic.set_xlabel(k,fontsize=8)
        t=obs[(obs.dr4==a.dr4)&obs.main&obs.psi.notna()]
        for j,(x,colour) in enumerate([(t[t.old],BLUE),(t[t.new],AMBER)]):
            ax=f.add_subplot(grid[i,j+1])
            p=projected(a.theta,x.psi.to_numpy())
            y=x.g_mag-x.g_mag.median()
            limits.append(max(abs(y)+x.sigma))
            ax.axhline(0,lw=1,ls="--",color=GREY)
            ax.errorbar(p,y,yerr=x.sigma,fmt="o",color=colour,ms=4.2,mec="white",
                        mew=.32,elinewidth=.85,alpha=.90)
            r=pd.Series(p).corr(pd.Series(y.to_numpy()),method="spearman")
            if j:
                assert abs(r-a.r)<1e-8
            ax.set_title(f"{['Earlier G (reprocessed)','Later G'][j]}     r = {r:+.2f}",color=colour,pad=6)
            ax.set(xlim=(-.02,1.02),xticks=np.arange(0,1.01,.25))
            ax.grid(axis="y",color=GRID,lw=.55)
            if j:
                ax.tick_params(labelleft=False)
            if i==3:
                ax.set_xlabel("Fraction of pair separation along the scan")
            axes.append(ax)
    limit=np.ceil(20*max(limits))/20.
    for ax in axes:
        ax.set_ylim(limit,-limit)
    f.text(.055,.073,"Vertical scale   G magnitude relative to the median. Higher points are brighter. Bars show single-visit errors.",
           fontweight="bold",fontsize=9.5)
    f.text(.055,.042,"The rank correlation r uses magnitude, so a positive value means fainter light at right. Roman F146, north up and east left.",
           color=GREY,fontsize=9.2)
    finish(f,"directions")


if __name__=="__main__":
    examples()
    directions()
