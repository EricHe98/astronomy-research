"""Adversarial follow-up on optical colour. Match optical epochs and test field response."""
import numpy as np
import pandas as pd
from basics import read,save,C
from optical import arrays
from paired import series
from fitting import fit
from atmospheres import infer


def test(a,grid):
    g=series(a.KIC,"g")
    r=series(a.KIC,"r")
    w=series(a.KIC,"w1")
    out=[]
    def run(label,g,r,aw):
        row=dict(KIC=a.KIC,group=a.group,test=label,ng=len(g),nr=len(r))
        out.append(row)
        if min(len(g),len(r))<50 or not np.isfinite(aw):
            return
        x,y=[fit(*arrays(z)[:4])[0] for z in (g,r)]
        if max(x["cond"],y["cond"])>5 or min(x["d1"]+x["d2"],y["d1"]+y["d2"])<.1:
            return
        alt=a._replace(g_A=x["A"],r_A=y["A"],w1_A=aw)
        m=infer(alt,grid,0)
        if m["status"]=="ok":
            row.update(g=x["A"],r=y["A"],w1=aw,pred=m["g"],residual=m["g_residual"])
    run("all",g,r,a.w1_A)
    g=g.copy()
    r=r.copy()
    # Same local observing night, separate phases. No interpolation between filters.
    g["night"]=np.floor(g.mjd).astype(int)
    r["night"]=np.floor(r.mjd).astype(int)
    common=np.intersect1d(g.night,r.night)
    run("same_nights",g[g.night.isin(common)],r[r.night.isin(common)],a.w1_A)
    v=pd.read_csv(C/f"lc-{a.KIC}.csv",dtype={"oid":str})
    v=v[v.catflags==0].sort_values(["magerr","oid"]).drop_duplicates(["filtercode","expid"])
    for name,flag in [("low_airmass",v.airmass<1.5),("low_zp_scatter",v.magzprms<=v.magzprms.median())]:
        mjd=v.loc[flag,"mjd"].round(6)
        run(name,g[g.mjd.round(6).isin(mjd)],r[r.mjd.round(6).isin(mjd)],a.w1_A)
    start=max(g.t.min(),r.t.min(),w.t.min())
    stop=min(g.t.max(),r.t.max(),w.t.max())
    z=w[w.t.between(start,stop)]
    if len(z)>=40:
        aw=fit(*arrays(z)[:4])[0]
        run("overlap",g[g.t.between(start,stop)],r[r.t.between(start,stop)],aw["A"] if aw["cond"]<5 else np.nan)
    return out


def main():
    p=read("physical").query("included")
    x=read("pairs").query("included")
    p=p[p.KIC.isin(x[(x.g_n>=100)&(x.g_cond<5)].KIC)]
    grid=read("surface_grid").query("model=='CK40'")
    results=[r for a in p.itertuples() for r in test(a,grid)]
    t=pd.DataFrame(results)
    save(t,"blue_check")
    print(t.groupby(["group","test"]).residual.agg(["count","median",lambda x:sum(x<0)]).round(4).to_string())
    print(t[t.group=="unequal"].pivot(index="KIC",columns="test",values="residual").round(3))


if __name__=="__main__":
    main()
