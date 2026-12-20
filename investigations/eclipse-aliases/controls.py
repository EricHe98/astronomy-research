"""Choose controls using previously examined catalogues only. No TESS photometry."""
from census import HERE,pd,np,save,get,PRIOR,SOURCES,unit
from pilot import pilot,tess,vizier
from forecast import plan
import io


def order():
    x=pilot()
    v=pd.read_csv(io.BytesIO(get("previous.csv",PRIOR+"verdicts.csv")),
                  dtype={"source_id":str,"dr4":str})
    z=v[v.eclipse & v.kind.eq("C") & v.factor_current.eq(1) & v.factor_newer.eq(1) &
        v.new_vs_current.eq(1) & v.current.between(.21,.6) & v.phot_g_mean_mag.lt(18) &
        v.depth_i.gt(.10) & (v.period4/v.current-1).abs().lt(.0001)].copy()
    assert len(z)==906
    rankings=[]
    for a in x[x.ogle.isin(["OGLE-LMC-ECL-40904","OGLE-LMC-ECL-40989"])].itertuples():
        d=np.linalg.norm(unit(z.ra,z.dec)-unit(a.ra,a.dec),axis=1)
        separation=np.degrees(2*np.arcsin(d/2))
        diff=((z.phot_g_mean_mag-a.phot_g_mean_mag)/.55)**2
        diff+=(np.log(z.current/a.period4)/.20)**2
        diff+=(np.log(z.depth_i/a.depth_i)/.38)**2
        diff+=((z.bp_rp-a.bp_rp)/.40)**2
        diff+=(separation/12)**2
        t=z[["source_id","ogle","ra","dec","current","period4","phot_g_mean_mag","depth_i","bp_rp"]].copy()
        t["separation"]=separation
        t["distance2"]=diff
        t["paired"]=a.ogle
        t=t.sort_values(["distance2","source_id"]).reset_index(drop=True)
        t["rank"]=1+np.arange(len(t))
        rankings.append(t)
    return pd.concat(rankings,ignore_index=True)


def main():
    r=order()
    save(r,"control_order")
    chosen=set()
    checks=[]
    visits=[]
    for tag,x in r.groupby("paired"):
        count=0
        for a in x.itertuples():
            if count==10:
                break
            if a.source_id in chosen:
                continue
            data=dict(ogle=a.ogle,source_id=a.source_id,rank=a.rank,paired=tag)
            rec=dict(data)
            rec.update(selected=False)
            checks.append(rec)
            t=vizier(a,"IV/39/tic82","tic",["TIC","RAJ2000","DEJ2000","Tmag","GAIA"])
            t=[s for s in t if s["GAIA"]==a.source_id and s["Tmag"]]
            if len(t)!=1:
                rec["reason"]="ambiguous or missing TIC"
                continue
            rec.update(TIC=t[0]["TIC"])
            rec.update(plan(a,float(t[0]["Tmag"]),a.depth_i))
            if not rec["useful"]:
                rec["reason"]="forecast"
                continue
            sectors=tess(a.ra,a.dec)
            rec["sectors"]=len(sectors)
            rec["sensors"]=len(set(s[1:] for s in sectors))
            if len(sectors)<4 or rec["sensors"]<2:
                rec["reason"]="coverage"
                continue
            chosen.add(a.source_id)
            count+=1
            rec.update(selected=True,reason="control")
            # Match the span using four dates. Explicitly preserve all omitted sectors.
            indices=set(np.rint(np.linspace(0,len(sectors)-1,4)).astype(int))
            if len(set(sectors[i][1:] for i in indices))==1:
                other=next(i for i,s in enumerate(sectors) if s[1:]!=sectors[0][1:])
                indices.remove(min(i for i in indices if i>0))
                indices.add(other)
            for i,(n,c,d) in enumerate(sectors):
                visits.append(dict(**data,sector=n,camera=c,ccd=d,use=i in indices))
            print(a.ogle,a.rank,tag,count,round(rec["margin"],1),len(sectors),flush=True)
    assert len(chosen)==20
    save(pd.DataFrame(checks),"control_checks")
    save(pd.DataFrame(visits),"control_sectors")
    save(pd.DataFrame(SOURCES).drop_duplicates("file"),"control_sources")


if __name__=="__main__":
    main()
