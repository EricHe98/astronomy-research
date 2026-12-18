"""Compute distances to two candidate sources. Never convert the screen to assignments."""
import json
from hashlib import sha256
import numpy as np
import pandas as pd
from census import HERE,CACHE,WREN,table,write
from controls import vectors,FRAMES
from detect import read
from audit import unique

PHYS="select pl_name,hostname,pl_orbper,pl_rade,pl_radeerr1,pl_radeerr2,pl_trandep,pl_trandeperr1,pl_trandeperr2,st_teff,st_tefferr1,st_tefferr2,st_rad,st_raderr1,st_raderr2,st_mass,st_masserr1,st_masserr2,sy_dist,sy_disterr1,sy_disterr2,sy_jmag,sy_jmagerr1,sy_kepmag,pl_rade_reflink,st_rad_reflink,sy_dist_reflink from pscomppars where pl_name like 'Kepler-%' order by pl_name"
KEPLER=2011.35
ROMAN=2026.8


def decision(row,z,floor,kic):
    # z is secondary minus primary at the Kepler epoch. Allow every photocentre
    # from the primary to the midpoint. Minimise over the segment for each hypothesis.
    res={}
    for f in FRAMES:
        v=np.array([row[f+"_e"],row[f+"_n"]])
        origin=kic if f=="kic" else np.zeros(2)
        for label,x in [("primary",0),("secondary",1)]:
            frac=np.clip(x-(v@z)/(z@z),0,.5) if f=="oot" else 0.
            pred=origin+(x-frac)*z
            r=v-pred
            u=f+"_"+label
            res[u+"_shift"]=frac
            res[u+"_pred_e"],res[u+"_pred_n"]=pred
            res[u+"_de"],res[u+"_dn"]=r
            res[u+"_dist"]=np.linalg.norm(r)
        res[f+"_limit"]=3*row[f+"_sig"]+floor[f]
    ok=all(np.isfinite(v) for v in res.values())
    target=all(res[f+"_primary_dist"]<=res[f+"_limit"] for f in FRAMES)
    alt=all(res[f+"_secondary_dist"]>res[f+"_limit"] for f in FRAMES)
    return dict(**res,complete=ok,primary_consistent=ok and target,
                alternative_outside_both=ok and alt,screen=ok and target and alt)


def run():
    info=json.loads((HERE/"comparison.json").read_text())
    cal=json.loads((HERE/"controls.json").read_text())["empirical"]
    p=vectors(read("population").query("koi_disposition=='CONFIRMED'").merge(read("dr25")))
    pri=read("positions").query("primary").set_index("kepid")
    j=read("j_fields").set_index("kepid")
    six=read("six").query("rule=='main' and match==True").set_index("kepid")
    lit=read("furlan_check")
    phys=table("phys.csv",PHYS)
    z=p.drop_duplicates("kepoi_name").merge(phys,left_on="kepler_name",right_on="pl_name",how="left")
    missing=z[z.pl_name.isna()]
    where=" or ".join(f"(ra between {r.ra-.002:.6f} and {r.ra+.002:.6f} and dec between {r.dec-.002:.6f} and {r.dec+.002:.6f})" for r in missing.itertuples())
    altq=PHYS.split(" from pscomppars")[0]+",ra,dec from pscomppars where "+where+" order by pl_name"
    alt=table("ps_aliases.csv",altq)
    attempts=[]
    for i,r in missing.iterrows():
        sep=3600*np.hypot((alt.ra-r.ra)*np.cos(np.deg2rad(r.dec)),alt.dec-r.dec)
        diff=abs(alt.pl_orbper/r.koi_period-1)
        good=(sep<=3)&(diff<.003)
        attempts.append(dict(kepoi_name=r.kepoi_name,name=r.kepler_name,matches=good.sum(),
            alias=alt[good].pl_name.iloc[0] if good.sum()==1 else None,
            separation=sep[good].min(),fractional_period_error=diff[good].min()))
        if good.sum()==1:
            z.loc[i,phys.columns]=alt.loc[good,phys.columns].iloc[0]
    write(pd.DataFrame(attempts),"aliases")
    z["kp_ceiling"]=2.5*np.log10(1.e6/z.koi_depth-1)
    cols=["kepid","kepoi_name","kepler_name","koi_period","koi_depth","koi_prad","kp_ceiling"]
    write(z[cols+list(phys.columns)],"physical")
    (HERE/"physical.json").write_text(json.dumps(dict(query=PHYS,alias_query=altq,
            alias_sha256=sha256((CACHE/"ps_aliases.csv").read_bytes()).hexdigest(),
            sha256=sha256((CACHE/"phys.csv").read_bytes()).hexdigest()),indent=2)+"\n")
    jp=read("j_peaks").query("accepted")
    output=[]
    for row in p.to_dict("records"):
        k=row["kepid"]
        r=pri.loc[k]
        mu=np.array([r.pmRA,r.pmDE])*.001
        kic=np.array([r.east00,r.north00])+(KEPLER-2000)*mu
        key={v:row[v] for v in ["kepid","kepoi_name","kepler_name","source","m_KOI","Sep","PA",
                  "koi_kepmag","secure","inside","oot_e","oot_n","oot_sig","kic_e","kic_n","kic_sig"]}
        key.update(primary_kic_e=kic[0],primary_kic_n=kic[1],bright=row["koi_kepmag"]<12,
                   comparable=3*max(row["oot_sig"],row["kic_sig"])>=row["Sep"])
        candidates=[]
        if k in WREN:
            rr=six.loc[k]
            matches=[]
            for method in ("moffat","rotation"):
                peaks=unique(jp[(jp.kepid==k)&(jp.method==method)])
                dist=np.minimum(np.hypot(peaks.east-rr.east,peaks.north-rr.north),
                                np.hypot(peaks.east-rr.fixed_e,peaks.north-rr.fixed_n))
                matches.append(peaks[dist<=.30])
            verified=(rr.nmatch==1 and all(len(t)==1 for t in matches))
            if verified:
                candidates.append(("roman",np.array([rr.east,rr.north]),ROMAN))
                candidates.append(("j",matches[0][["east","north"]].iloc[0].to_numpy(float),j.loc[k,"epoch"]))
        else:
            rr=lit[(lit.kepid==k)&(lit.letter==row["m_KOI"])&(lit.sep==row["Sep"])].iloc[0]
            # Use a measured Roman direction only when a signed earlier vector supports it.
            if rr.error<=.18:
                candidates.append(("roman",np.array([rr.east,rr.north]),ROMAN))
            elif row["secure"]<2 and rr.any_error<=.18:
                candidates.append(("single",np.array([rr.any_e,rr.any_n]),ROMAN))
        if not candidates:
            output.append(dict(**key,basis="unverified"))
        for basis,position,epoch in candidates:
            sys=max(.1,info["j" if basis=="j" else "roman"]["p95"])
            dt=epoch-KEPLER
            motion=.010*abs(dt)
            floor={f:sys+motion+cal[f]["floor"] for f in FRAMES}
            for model,offset in [("comoving",position),("fixed",position+dt*mu)]:
                out=decision(row,offset,floor,kic)
                output.append(dict(**key,basis=basis,model=model,epoch=epoch,sys=sys,motion=motion,
                                   secondary_e=offset[0],secondary_n=offset[1],**out))
    d=pd.DataFrame(output)
    write(d,"geometry")
    print("Both motion cases by planet-pair and instrument")
    b=d[(d.secure>=2)&(d.basis!="unverified")]
    print(b.groupby(["source","basis"]).size()/2)
    print(b[b.source=="Fung"][["kepler_name","basis","model","oot_secondary_dist","oot_limit",
                         "kic_secondary_dist","kic_limit","primary_consistent","screen"]].round(2).to_string(index=False))


if __name__=="__main__":
    run()
