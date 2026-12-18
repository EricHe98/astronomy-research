"""Signed comparisons, held-out astrometry, actual competing peaks and wrong-angle tests."""
import json
import numpy as np
import pandas as pd
from census import HERE,WREN,write
from detect import read

RNG=np.random.default_rng(180726)


def coords(v):
    return v[["east","north"]].to_numpy(float).reshape(-1,2)


def rot(v,angle):
    c,s=np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
    return np.asarray(v)@np.array([[c,-s],[s,c]])


def nearest(v,p):
    if not len(v):
        return np.nan,np.nan,np.nan
    d=np.linalg.norm(v-p,axis=1)
    i=np.argmin(d)
    return *v[i],d[i]


def bootstrap(t,field,by):
    v=t.groupby(by)[field].agg(["sum","size"]).to_numpy()
    x=v[RNG.integers(len(v),size=(3000,len(v)))].sum(axis=1)
    return np.round(np.quantile(x[:,0]/x[:,1],[.025,.975]),5).tolist()


def compare():
    p=read("population").query("koi_disposition=='CONFIRMED'")
    g=pd.read_csv(HERE/"positions.csv",dtype={"Source":str})
    a=g[g.primary].set_index("kepid")
    jd=read("j_fields").set_index("kepid")
    jp=read("j_peaks").query("accepted")
    src=read("sources")
    rep=src[(src.n>=2)&(src.rule=="main")].copy()
    gaia,prior,other,special,null=[],[],[],[],[]
    q=read("quality")
    for k,t in p.groupby("kepid"):
        star=a.loc[k]
        secure=star.secure>=2
        block="+".join(sorted(set(f.split("_")[2] for f in q.loc[(q.kepid==k)&(q.edge_pix>0),"file"])))
        results=src[src.kepid==k]
        rm=rep[rep.kepid==k]
        vals=coords(rm)
        j=jp[jp.kepid==k]
        main=coords(j[j.method=="moffat"])
        alt=coords(j[j.method=="rotation"])
        yr=jd.loc[k,"epoch"] if k in jd.index else np.nan
        mu=star[["pmRA_adopted","pmDE_adopted"]].to_numpy(float)*.001
        for r in g[(g.kepid==k)&(~g.primary)].itertuples():
            pos=np.array([(r.RA_ICRS-star.RA_ICRS)*np.cos(np.deg2rad(star.dec)),r.DE_ICRS-star.DE_ICRS])*3600
            dm=np.array([r.pmRA_adopted,r.pmDE_adopted])*.001-mu
            exists=np.isfinite(r.pmRA+star.pmRA+r.pmDE+star.pmDE)
            for method,peaks,epoch in [("roman",vals,2026.8),("j",main,yr),("rot",alt,yr)]:
                if not np.isfinite(epoch):
                    continue
                v=pos+dm*(epoch-2016)
                x,y,err=nearest(peaks,v)
                sep=np.linalg.norm(v)
                gaia.append(dict(kepid=k,other=r.Source,method=method,epoch=epoch,pm_pair=exists,
                    primary_sample=secure,block=block,gmag=r.Gmag,pred_e=v[0],pred_n=v[1],sep=sep,
                    east=x,north=y,de=x-v[0],dn=y-v[1],error=err,
                    eligible=secure and exists and 1<=sep<=2.5,matched=err<=.5))
        for r in t.drop_duplicates(["m_KOI","Sep"]).itertuples():
            if r.source=="Furlan":
                v=r.Sep*np.array([np.sin(np.deg2rad(r.PA)),np.cos(np.deg2rad(r.PA))])
                single=coords(results[results.rule=="main"])
                x,y,err=nearest(vals,v)
                i,l,op=nearest(vals,-v)
                u,b,one=nearest(single,v)
                m,n,je=nearest(main,v)
                prior.append(dict(kepid=k,letter=r.m_KOI,sep=r.Sep,pa=r.PA,primary_sample=secure,
                    inside=star.inside,pred_e=v[0],pred_n=v[1],east=x,north=y,de=x-v[0],dn=y-v[1],
                    error=err,opposite_error=op,opposite_e=i,opposite_n=l,any_error=one,any_e=u,any_n=b,
                    j_error=je,j_e=m,j_n=n))
                continue
            for rule in ("main","strict","broad"):
                rr=results[(results.rule==rule)&(results.n>=2)]
                good=rr[abs(rr.sep-r.Sep)<=.18]
                for row in (list(rr.itertuples()) or [None]):
                    item=dict(kepid=k,rule=rule,reported=r.Sep,nmatch=len(good),block=block)
                    if row is None:
                        special.append(item)
                        continue
                    v=np.array([row.east,row.north])
                    bg=v+mu*(2026.8-yr)
                    ok=abs(row.sep-r.Sep)<=.18
                    item.update(east=v[0],north=v[1],match=ok,sep=row.sep,delta=row.sep-r.Sep,
                                pa=row.pa,n=row.n,span=row.span,diverse=row.diverse)
                    for key,pred in [("comoving",v),("fixed",bg)]:
                        u,b,je=nearest(main,pred)
                        _,_,ae=nearest(alt,pred)
                        item.update({key+"_e":pred[0],key+"_n":pred[1],key+"_j_e":u,
                            key+"_j_n":b,key+"_j_err":je,key+"_rotation_err":ae})
                    special.append(item)
                    if rule!="main":
                        continue
                    for angle in range(0,360,30):
                        for method,data,locations,tol in [("roman",vals,[v],.18),("j",main,[v,bg],.30)]:
                            errors=[nearest(data,rot(z,angle))[2] for z in locations]
                            null.append(dict(kepid=k,match=ok,source_pa=row.pa,method=method,angle=angle,
                                          block=block,error=min(errors),hit=min(errors)<=tol))
            # No empty-aperture assumption. Each control has a reported neighbour of its own.
            z=a[(a.secure>=2)&(~a.index.isin(WREN))].copy()
            z["dk"]=abs(z.koi_kepmag-star.koi_kepmag)
            for h in z.sort_values(["dk","dist00"]).head(20).itertuples():
                rr=rep[rep.kepid==h.Index]
                at=rr[abs(rr.sep-r.Sep)<=.18]
                control_q=q[q.kepid==h.Index]
                det="+".join(sorted(set(f.split("_")[2] for f in control_q.loc[control_q.edge_pix>0,"file"])))
                other.append(dict(kepid=k,radius=r.Sep,control=h.Index,block=det,dk=h.dk,
                                min_delta=abs(rr.sep-r.Sep).min(),n=len(at),hit=len(at)>0))
    info={}
    for rows,name in [(gaia,"gaia_check"),(prior,"furlan_check"),(other,"radius_null"),
                      (special,"six"),(null,"angle_null")]:
        write(pd.DataFrame(rows),name)
    g=pd.DataFrame(gaia)
    for m in ("roman","j","rot"):
        b=g[g.eligible&(g.method==m)]
        e=b[b.matched].groupby("kepid").error.max()
        info[m]=dict(eligible=len(b),matched=int(b.matched.sum()),hosts=len(e),
            p95=e.quantile(.95),median=e.median(),max=e.max())
    angle=pd.DataFrame(null)
    for method in ("roman","j"):
        b=angle[angle.match&(angle.angle!=0)&(angle.method==method)]
        info[method+"_angles"]=dict(trials=len(b),hits=int(b.hit.sum()),host_ci=bootstrap(b,"hit","kepid"),
                                        block_ci=bootstrap(b,"hit","block"))
    b=pd.DataFrame(other)
    info["radii"]=dict(trials=len(b),hits=int(b.hit.sum()),controls=b.control.nunique(),
                      host_ci=bootstrap(b,"hit","control"),block_ci=bootstrap(b,"hit","block"))
    print(info)
    (HERE/"comparison.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__=="__main__":
    compare()
