"""New observing metadata and catalogue history for the ten already known conflicts.

No third-mission epochs, pixels, spectral products or new period searches.
"""
import io
import json
from census import (get, save, np, pd, SOURCES, TESS, VIZ, TAP, PRIOR, OCVS, ARC, unit)


def pilot():
    v=pd.read_csv(io.BytesIO(get("previous.csv",PRIOR+"verdicts.csv")),
                  dtype={"source_id":str,"dr4":str})
    x=v[v.eclipse & v.tier.eq(2) & v.factor_current.eq(0)].copy()
    assert len(x)==10 and len(v[v.eclipse & v.tier.eq(2)])==3241
    return x


def tess(ra,dec):
    raw=get(f"sectors_{ra:.8f}_{dec:.8f}.json",TESS,dict(ra=ra,dec=dec,radius="1s"))
    data=json.loads(raw)["results"]
    out=sorted({(int(k["sector"]),int(k["camera"]),int(k["ccd"])) for k in data})
    return out


def vizier(a,cat,tag,cols):
    p={"-source":cat,"-c":f"{a.ra:.10f} {a.dec:.10f}","-c.rs":"3",
       "-out":",".join(cols),"-out.max":"unlimited"}
    z=get(f"{tag}_{a.source_id}.tsv",VIZ,p).decode("latin1")
    assert "ERROR" not in z and "#RESOURCE" in z
    lines=[l for l in z.splitlines() if l.strip() and not l.startswith("#")]
    if not lines:
        return []
    assert lines[0].split("\t")==cols,lines[0]
    return [dict(zip(cols,[k.strip() for k in l.split("\t")],strict=True)) for l in lines[3:]]


def neighbourhood(a,check_id=True):
    sql=("SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_rp_mean_mag,pmra,pmdec,"
         "parallax,parallax_error,ruwe,duplicated_source,ipd_frac_multi_peak,phot_variable_flag "
         "FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{a.ra:.10f},{a.dec:.10f},0.03))")
    p=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=20000,QUERY=sql)
    z=get(f"sky_{a.source_id}.csv",TAP,p)
    t=pd.read_csv(io.BytesIO(z),dtype={"source_id":str})
    assert len(t)<20000 and t.source_id.is_unique
    t["offset"]=2*ARC*np.arcsin(np.linalg.norm(unit(t.ra,t.dec)-unit(a.ra,a.dec),axis=1)/2)
    t=t.sort_values(["offset","source_id"]).reset_index(drop=True)
    if check_id:
        assert t.iloc[0].source_id==a.source_id
    return t


def designations():
    out={}
    for area in ["lmc","smc"]:
        base=OCVS+area+"/ecl/"
        a=get(area+"_ecl.dat",base+"ident.dat").decode("latin1")
        b=get(area+"_remarks.txt",base+"remarks.txt").decode("latin1")
        for line in a.splitlines():
            if line.strip():
                k=line[:18]
                out[k]=dict(id4=line[49:65].strip(),id3=line[66:81].strip(),
                            id2=line[82:97].strip(),alias=line[98:].strip(),notes="")
        for line in b.splitlines():
            if line[:18] in out:
                out[line[:18]]["notes"]+=line[18:].strip()
    return out


def main():
    x=pilot()
    ids=designations()
    summaries=[]
    prior=[]
    observations=[]
    nearby=[]
    for a in x.itertuples():
        sectors=tess(a.ra,a.dec)
        for n,c,d in sectors:
            observations.append(dict(ogle=a.ogle,sector=n,camera=c,ccd=d))
        key=dict(ogle=a.ogle,source_id=a.source_id)
        vs=vizier(a,"B/vsx/vsx","vsx",["OID","Name","Type","Period","RAJ2000","DEJ2000"])
        tic=vizier(a,"IV/39/tic82","tic",["TIC","RAJ2000","DEJ2000","Tmag","GAIA"])
        for label,cat in [("tic",tic),("vsx",vs)]:
            for m in cat or [{}]:
                prior.append(dict(**key,catalogue=label,found=bool(m),**m))
        t=neighbourhood(a)
        main=t.iloc[0]
        neighbours=t.iloc[1:]
        for r in t[t.offset.le(42)].itertuples():
            nearby.append(dict(ogle=a.ogle,**{k:getattr(r,k) for k in t.columns}))
        # Use G as a proxy for crowding here. Never treat it as measured TESS dilution.
        mag=neighbours.phot_g_mean_mag
        fg=10**(-.4*(mag-a.phot_g_mean_mag))
        blends={f"g_flux_ratio_{h}":fg[neighbours.offset.le(h)].sum() for h in [6,21,42,63]}
        rec={k:getattr(a,k) for k in ("ra dec kind current p3 period4 frequency_error4 max_i "
                 "depth_i depth2_i phot_g_mean_mag bp_rp pmra pmdec prior_catalogue").split()}
        summaries.append(dict(**key,**ids[a.ogle],**rec,parallax=main.parallax,
                              parallax_error=main.parallax_error,sectors=len(sectors),
                              sensors=len(set(s[1:] for s in sectors)),
                              near_arcsec=neighbours.offset.min(),**blends))
        print(a.ogle,len(sectors),len(t),len(vs),len(tic),flush=True)
    save(pd.DataFrame(summaries),"pilot")
    save(pd.DataFrame(prior),"pilot_catalogues")
    save(pd.DataFrame(observations),"pilot_sectors")
    save(pd.DataFrame(nearby),"pilot_neighbours")
    save(pd.DataFrame(SOURCES),"pilot_sources")


if __name__=="__main__":
    main()
