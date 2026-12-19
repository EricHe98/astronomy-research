"""Make the failure visible on the same intensity scale as the sensitivity experiment."""
from sky import *
from evidence import plt,INK
from collections import Counter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib


def native(block):
    obs=read("images_"+block)
    control=read("challenge_"+block).iloc[0]
    count=Counter()
    tally=[]
    for r in obs.itertuples():
        with np.load(PATCH/(r.name+".npz")) as z:
            dx,dy=np.linalg.inv(json.loads(r.jac))@np.array([control.rival_east,control.rival_north])
            i,j=round(r.y+dy),round(r.x+dx)
            flag=int(z["dq"][i,j])
            count[flag]+=1
            tally.append(dict(visit=block,step=r.step,x=j,y=i,dq=flag))
    save(pd.DataFrame(tally),"bright_core_"+block)
    print(block,count)
    summary=[]
    for tag in [block,block+"_jump"]:
        with np.load(C/("maps-"+tag+".npz")) as m:
            ij=np.unravel_index(np.argmin(np.hypot(E-control.rival_east,N-control.rival_north)),E.shape)
            for model in ("pointing","field"):
                record=read("position_omissions_"+tag)
                z=record[record.model==model].reset_index(drop=True)
                z["separation"]=np.hypot(z.primary_e-z.second_e,z.primary_n-z.second_n)
                k=z.separation.idxmax()
                alt=m[model+"_drop"][k]
                p,images,info=locate(alt)
                assert np.allclose(p[1],[z.second_e[k],z.second_n[k]])
                row=dict(visit=block,allow_jump=tag.endswith("jump"),model=model,frames=len(obs),
                         grid_good=int(m["use"][ij]),missed=int((FIELD&~np.isfinite(m[model][2])).sum()),
                         omissions=len(z),displaced=(z.separation>.15).sum(),
                         worst_hours=z.hours[k],worst_group=z.group[k],worst_separation=z.separation[k],
                         worst_east=p[1,0],worst_north=p[1,1])
                summary.append(row)
    q=pd.DataFrame(summary)
    save(q,"mask_audit_"+block)
    print(q.round(4).to_string(index=False))


def figure():
    maps=[]
    for tag in ["late","late_jump"]:
        with np.load(C/("maps-"+tag+".npz")) as m:
            drop=read("position_omissions_"+tag)
            drop=drop[drop.model=="pointing"].reset_index(drop=True)
            k=drop.index[(drop.hours==2)&(drop.group==6)].item()
            _,test,_=locate(m["pointing_drop"][k])
            challenge=np.load(C/("challenge-"+tag+"-pointing.npz"))["maps"]
            maps.append([m["pointing"][2],test[2],challenge[2]])
    pos=read("locations_late").iloc[0]
    star=read("challenge_late").iloc[0]
    fig,axes=plt.subplots(2,3,figsize=(11.5,8.5),dpi=155)
    fig.subplots_adjust(left=.108,right=.935,top=.80,bottom=.19,hspace=.18,wspace=.09)
    fig.text(.065,.945,"How the bright neighbour changes the answer",fontsize=20,weight="bold")
    fig.text(.065,.9,"Inconclusive location   ·   Roman F146   ·   Long visit   ·   Pointing model without the extra field correction",fontsize=11)
    labels=["All 648 exposures","Hours 12–14 removed","Artificial pulse on neighbour"]
    for j,title in enumerate(labels):
        axes[0,j].set_title(title,fontsize=11,pad=9)
    high=max(np.nanmax(z[FIELD]) for row in maps for z in row)
    for i,row in enumerate(maps):
        for j,v in enumerate(row):
            ax=axes[i,j]
            r=R*PIX+PIX/2
            cmap=matplotlib.colormaps["inferno"].with_extremes(bad="#94a4ab")
            im=ax.imshow(v,origin="lower",extent=(r,-r,-r,r),interpolation="nearest",vmin=0,vmax=high,cmap=cmap)
            ax.set(xlim=(1.03,-1.03),ylim=(-1.42,.64),xticks=[.75,0,-.75],yticks=[-1,-.5,0,.5])
            if i==0:
                ax.tick_params(labelbottom=False)
            if j:
                ax.tick_params(labelleft=False)
            else:
                ax.set_ylabel(("Strict mask" if i==0 else "Jump-only flags admitted")+"\nNorth offset (arcsec)",fontsize=10)
            ax.add_patch(plt.Circle((pos.anchor_e,pos.anchor_n),.18,edgecolor="#61f1de",facecolor="none",lw=1.6))
            ax.add_patch(plt.Circle((star.rival_east,star.rival_north),.18,edgecolor="white",facecolor="none",ls="--",lw=1.4))
            p,_,_=peak(v)
            ax.plot(*p,"+",ms=12,mew=3,c="black")
            ax.plot(*p,"+",ms=10,mew=1.6,c="white")
    cax=fig.add_axes([.25,.13,.53,.015])
    fig.colorbar(im,cax=cax,orientation="horizontal",label="Fitted variation in the image count rate (DN/s)")
    fig.text(.065,.048,"Turquoise circle = target     •     Dashed circle = bright neighbour     •     Cross = highest peak     •     Grey = insufficient coverage",size=9.5)
    fig.text(.065,.021,"East points left. The first two columns show the 2.11-hour signal. The last tests a different pulse deliberately added to the neighbour.",size=9.5)
    fig.savefig(HERE/"neighbour.png")
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("block",choices=["early","late"])
    name=p.parse_args().block
    native(name)
    if name=="late":
        figure()
