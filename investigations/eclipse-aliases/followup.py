"""Catalogue and feasibility checks for every candidate on the new roster."""
from census import save,pd,np,HERE,SOURCES
from pilot import designations,tess,vizier,neighbourhood
from forecast import predict
from history import search


def main():
    x=pd.read_csv(HERE/"candidates.csv",dtype={"source_id":str})
    x=x[x.flag & x.group.eq("new")]
    ids=designations()
    checks=[]
    prior=[]
    observations=[]
    other=[]
    nearby=[]
    for a in x.itertuples():
        key=dict(ogle=a.ogle,source_id=a.source_id)
        sectors=tess(a.ra,a.dec)
        for n,c,d in sectors:
            observations.append(dict(ogle=a.ogle,sector=n,camera=c,ccd=d))
        vs=vizier(a,"B/vsx/vsx","vsx",["OID","Name","Type","Period","RAJ2000","DEJ2000"])
        tic=vizier(a,"IV/39/tic82","tic",["TIC","RAJ2000","DEJ2000","Tmag","GAIA"])
        for label,cat in [("tic",tic),("vsx",vs)]:
            for m in cat or [{}]:
                prior.append(dict(**key,catalogue=label,found=bool(m),**m))
        other.extend(search(a))
        t=neighbourhood(a,check_id=False)
        for r in t[t.offset.le(42)].itertuples():
            nearby.append(dict(ogle=a.ogle,**{k:getattr(r,k) for k in t.columns}))
        main=t.iloc[0]
        neighbours=t.iloc[1:]
        flux=10**(-.4*(neighbours.phot_g_mean_mag-main.phot_g_mean_mag))
        ratios=[flux[neighbours.offset.le(h)].sum() for h in [6,21,42,63,108]]
        m=[s for s in tic if s["GAIA"]==main.source_id and s["Tmag"]]
        tic_ok=len(m)==1
        # An optimistic diagnostic for missing TIC values. It cannot qualify the source.
        tm=float(m[0]["Tmag"]) if tic_ok else min(a.max_i,a.phot_g_mean_mag)-.5
        b=predict(tm,a.depth_i,*ratios[2:])
        b.update({f"ratio{h}":v for h,v in zip([6,21,42,63,108],ratios)})
        b.update(none_g=int(neighbours.phot_g_mean_mag.isna().sum()),nearest=neighbours.offset.min())
        b["useful"]=b["margin"]>=4 and b["double_margin"]>=2 and b["ratio6"]<b["amplitude"]
        ccd=len(set(s[1:] for s in sectors))
        years=len(set((s[0]-1)//13 for s in sectors))
        ok=main.offset<.4 and abs(main.phot_g_mean_mag-a.phot_g_mean_mag)<.75
        span=min(a.u,a.v)>=1 and abs(a.u-a.v)>.2
        visit=len(sectors)>=4 and ccd>=2 and years>=2
        checks.append(dict(**key,**ids[a.ogle],**b,dr3=main.source_id,dr3_sep=main.offset,
                         tic_ok=tic_ok,match_ok=ok,two_clocks=span,years=years,sensors=ccd,
                         sectors=len(sectors),coverage=visit,use=ok and tic_ok and visit and span and b["useful"]))
        print(a.ogle,len(sectors),len(t),round(b["margin"],2),checks[-1]["use"],flush=True)
    save(pd.DataFrame(checks),"new_forecast")
    save(pd.DataFrame(observations),"new_sectors")
    save(pd.DataFrame(nearby),"new_neighbours")
    save(pd.DataFrame(prior),"new_catalogues")
    save(pd.DataFrame(other),"new_history")
    save(pd.DataFrame(SOURCES),"new_sources")


if __name__=="__main__":
    main()
