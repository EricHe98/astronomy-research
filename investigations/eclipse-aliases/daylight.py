"""Illustrate the daily beat by stacking actual TESS samples on a local-night clock."""
import matplotlib.pyplot as plt
from figures import header,finish,bars,BLUE,ORANGE,TEAL,LINE,FADE
from hardware import geometry
from tess_fit import CACHEFIT
from shape import epoch,ranges
from cutouts import read
from census import np,pd,save


def main():
    name="OGLE-LMC-ECL-40989"
    d=geometry(read("sectors_pilot"))
    d=d[d.ogle.eq(name)&d.full_on&d.usable]
    assert len(d)==16 and d["first"].nunique()==1
    t0=epoch(d)
    p=1/d["first"].iloc[0]
    q=1/d["second"].iloc[0]
    # Las Campanas mean solar midnight is near 04:43 UTC. BTJD is not UTC.
    # This only locates the illustrative daytime region (uncertainty ~2 h).
    offset=.5+70.7/360
    rows=[]
    for a in d.itertuples():
        with np.load(CACHEFIT/f"{a.source_id}_{a.sector}.npz") as z:
            t=z["t"]
            y=z["corrected"]
        midnight=np.arange(np.floor(t.min())-2,np.ceil(t.max())+2)+offset
        start=t0+np.rint((midnight-t0)/p)*p
        j=np.searchsorted(start,t,side="right")-1
        delta=24*(t-start[j])
        assert (delta>=0).all()
        # No sample can be counted in two nights. A small tail can exceed 24 h.
        b=np.floor(delta*2).astype(int)
        for k in sorted(set(b)):
            use=b==k
            rows.append(dict(ogle=name,sector=a.sector,detector=a.detector,year=a.year,
                             bin=k,hours=(k+.5)*.5,n=use.sum(),value=np.median(y[use])))
    r=pd.DataFrame(rows)
    assert r.n.sum()==d.kept.sum()
    save(r,"night_sectors")
    points=[]
    for k,z in r[r.bin.lt(48)].groupby("bin"):
        v=pd.DataFrame(ranges(z,["value"]))
        points.append(dict(hours=z.hours.iat[0],n=z.n.sum(),sectors=len(z),
                           median=z.value.median(),lo=v.lo.min(),hi=v.hi.max()))
    h=pd.DataFrame(points)
    save(h,"night")
    fig,ax=plt.subplots(figsize=(11.5,6))
    fig.subplots_adjust(left=.09,right=.962,bottom=.27,top=.74)
    header(fig,"What happens while it’s daylight in Chile?",
           "LMC 40989    /    Start both clocks at the same dip near midnight. By noon they disagree by half a cycle.",.09)
    ax.axvspan(9,15,color="#fff1ce",alpha=.89)
    ax.axhline(0,color=LINE)
    bars(ax,h.hours,h["median"],h.lo,h.hi,TEAL,"o")
    for target,color,level,label in [(p,BLUE,6.4,"Gaia spacing"),(q,ORANGE,5.1,"OGLE spacing")]:
        ticks=np.arange(0,24.45,24*target)
        ax.plot(ticks,np.full(len(ticks),level),ls="none",marker="v",color=color,ms=7)
        ax.text(.48,level,label,color=color,va="center",weight="bold",size=9.5)
    ax.set(xlim=(-.32,24.56),ylim=(-6.8,7.3),xticks=np.arange(0,25,2),yticks=[-6,-4,-2,0,2,4],
           ylabel="TESS flux change (electrons per second)",xlabel="Hours since the shared starting dip")
    ax.text(12,-6.3,"Around local noon",ha="center",color=FADE,fontsize=9)
    assert h.lo.min()>-6.8 and h.hi.max()<5
    finish(fig,"daylight","Triangles mark the two fixed spacings assuming two dips per orbit. The common start is chosen from Gaia’s cycle to illustrate the drift.\nDots combine TESS nights in 30-minute bins. Bars span 95% resampling ranges by sector, detector and year. Shading is approximate.",.09)
    print("Illustration",h.n.sum(),"of",r.n.sum(),"points in",len(h),"bins",h.sectors.min(),h.sectors.max())


if __name__=="__main__":
    main()
