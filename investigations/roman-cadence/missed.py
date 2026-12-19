"""Check both off-target secondary passes without replacing any first match."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import AsinhNorm
from align import path
from sky import N,PIX,FIELD
from images import MISSED,label_for,tested_index
from sensitivity import sensitivity
from windows import np,pd,C,HERE,read,save


def measurements():
    q=read("positions").query("lost_repeat and late_secondary_gate")
    a=read("neighbours_late").query("screen")
    assert len(a)==len(q)==2 and set(a.id)==set(q.id)==set(MISSED)
    r=pd.DataFrame([sensitivity(v,True) for v in a.itertuples()])
    save(r,"missed_errors")
    print(r[["id","min_score","conservative","survives","retained"]].round(5).to_string(index=False))
    for date in ("late","early"):
        z=read("neighbours_"+date)
        for v in q.itertuples():
            with np.load(path(v.id,date)) as raw:
                k=tested_index(raw,v.id,date)
                row=raw["row"][k]
                t=z[(z.id==v.id)&(z.row==row)].iloc[0]
                assert t.n==np.isfinite(raw["mag"][:,k]).sum()
                assert np.isclose(t.primary_score,getattr(v,date+"_score"))
                assert np.isclose(t.second_score,getattr(v,date+"_secondary_score"))


def maps():
    rows=[]
    for name in MISSED:
        for date in ("late","early"):
            tag=label_for(date,name)
            for flag in ("","_jump"):
                x=read("locations_"+tag+flag)
                y=read("challenge_"+tag+flag)
                for model,group in x.groupby("model"):
                    a=group[group.clock=="primary"].iloc[0]
                    b=group[group.clock=="second"].iloc[0]
                    g=y[y.method==model]
                    rows.append(dict(id=name,visit=date,jump=bool(flag),model=model,n=a.n,
                        anchor_e=a.anchor_e,anchor_n=a.anchor_n,primary=a.to_anchor,
                        secondary=b.to_anchor,separation=a.separation,error=max(a.error,b.error),
                        rival=max(a.rival_ratio,b.rival_ratio),both=group.screen.all(),
                        control=len(g)==1 and g.passed.all()))
    q=pd.DataFrame(rows)
    save(q,"missed_locations")
    print(q.round(4).to_string(index=False))


def figure():
    data=[]
    for name in MISSED:
        for date in ("late","early"):
            tag=label_for(date,name)
            where=read("locations_"+tag).query("model=='field'").reset_index(drop=True)
            with np.load(C/("maps-"+tag+".npz")) as m:
                planes=[m["field_image"],m["field"][0],m["field"][2]]
            data.append((name,date,planes,where))
    peak=max(np.nanmax(plane[FIELD]) for _,_,planes,_ in data for plane in planes[1:])
    stretch=max(np.nanmax(planes[0]) for _,_,planes,_ in data)
    fig=plt.figure(figsize=(10.8,14.6),facecolor="white")
    fig.text(.054,.960,"Where do the two missed stars change brightness?",weight="bold",fontsize=17,color="#193448")
    fig.text(.054,.933,"The turquoise ring marks the timing position. The red square marks the initial match where there was one.",
             fontsize=10,color="#193448")
    target=read("targets").set_index("id")
    grid=fig.add_gridspec(4,3,left=.118,right=.90,bottom=.101,top=.871,wspace=.065,hspace=.149)
    bound=float(N.max()+PIX/2)
    for j,(name,date,planes,where) in enumerate(data):
        loc=target.loc[name]
        raw=read("stars_"+date).query("id==@name").iloc[0]
        for i,plane in enumerate(planes):
            ax=fig.add_subplot(grid[j,i])
            if i:
                opts=dict(cmap=matplotlib.colormaps["inferno"].with_extremes(bad="#85929b"),vmin=0,vmax=peak)
            else:
                opts=dict(cmap=matplotlib.colormaps["magma"].with_extremes(bad="#85929b"),
                          norm=AsinhNorm(linear_width=.6,vmin=0,vmax=stretch))
            im=ax.imshow(plane,origin="lower",interpolation="nearest",
                         extent=(bound,-bound,-bound,bound),**opts)
            ax.add_patch(plt.Circle((where.anchor_e[0],where.anchor_n[0]),.16,
                         edgecolor="#40ebd9",facecolor="none",lw=1.4))
            if np.isfinite(raw.ra):
                east=3600*(raw.ra-loc.ra)*np.cos(np.deg2rad(loc.dec))
                north=3600*(raw.dec-loc.dec)
                ax.plot(east,north,"s",ms=10,mec="#ff6c61",mfc="none",mew=1.5)
            if i:
                point=where.iloc[i-1]
                for col,w in [("black",3),("white",1.15)]:
                    ax.plot(point.east,point.north,"+",mew=w,c=col,ms=10)
            if j==0:
                ax.set_title(["Roman field","Main pulse","Second pulse"][i],fontsize=12,pad=12,weight="bold")
            ax.set(xlim=(1.65,-1.65),ylim=(-1.65,1.65),xticks=[1,0,-1],yticks=[-1,0,1])
            if j==3:
                ax.set_xlabel("East (arcsec)")
            else:
                ax.tick_params(labelbottom=False)
            if not i:
                label=name[-5:]+"  ·  "+("21 h" if date=="late" else "7 h")
                ax.set_ylabel(label+"\nNorth (arcsec)")
            else:
                ax.tick_params(labelleft=False)
    fig.colorbar(im,cax=fig.add_axes([.918,.29,.012,.39]),label="Variable amplitude (DN/s)")
    fig.text(.054,.049,"Crosses mark peaks found freely on the sky. Grey marks missing pixels. Both visits use the original flags and field model.",size=9.8)
    fig.text(.054,.027,"The field images share a stretch. All eight pulse maps use one linear scale. The short second pulses failed the time test.",size=9.8)
    fig.savefig(HERE/"missed.png",dpi=150)
    plt.close(fig)


if __name__=="__main__":
    measurements()
    maps()
    figure()
