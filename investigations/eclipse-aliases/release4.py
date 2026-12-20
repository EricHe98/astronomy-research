"""A DR4-led position census with no DR3 or period requirement. No epochs."""
import io
import astropy.units as u
from astropy_healpix import HEALPix
from census import get, save, np, pd, HERE, SOURCES, TAP, ogle, near, sha256

SHIFT=49   # 35 + 2 * (12 - 5)


def intervals(o):
    hp=HEALPix(nside=32,order="nested")
    used=np.unique(hp.lonlat_to_healpix(o.ra.to_numpy()*u.deg,o.dec.to_numpy()*u.deg))
    keys=np.unique(np.r_[used,hp.neighbours(used).ravel()])
    keys=keys[keys>=0]
    for cells in np.split(keys,np.where(np.diff(keys)>24)[0]+1):
        for lo in range(int(cells[0]),int(cells[-1])+1,32):
            yield lo,min(lo+31,int(cells[-1]))


def table(sql,tag):
    params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=100000,QUERY=sql)
    f=f"{tag}_{sha256(sql.encode()).hexdigest()[:16]}.csv"
    r=get(f,TAP,params)
    t=pd.read_csv(io.BytesIO(r),dtype={"source_id":str,"dr3_source_id":str})
    assert len(t)<100000
    return t


def query(lo,hi):
    span=f"b.source_id BETWEEN {lo<<SHIFT} AND {((hi+1)<<SHIFT)-1}"
    fields="b.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.pmra,g.pmdec,g.ruwe,g.ipd_frac_multi_peak"
    sql=(f"SELECT {fields} FROM gaiadr4.vari_eclipsing_binary AS b "
         "JOIN gaiadr4.gaia_source AS g ON b.source_id=g.source_id WHERE "+span)
    x=table(sql,"fields4")
    assert x.source_id.is_unique and x.ra.notna().all() and x.dec.notna().all()
    assert x.source_id.astype("int64").between(lo<<SHIFT,((hi+1)<<SHIFT)-1).all()
    print(lo,hi,len(x),flush=True)
    return x


def main():
    stars=ogle()
    o=stars[stars.ogle.str.contains("-ECL-")].reset_index(drop=True)
    ranges=list(intervals(o))
    parts=[query(lo,hi) for lo,hi in ranges]
    x=pd.concat([v for v in parts if len(v)],ignore_index=True).sort_values("source_id").reset_index(drop=True)
    assert x.source_id.is_unique
    # Independently check that the join retained all source IDs in the padded ranges.
    tests=[f"(source_id BETWEEN {a<<SHIFT} AND {((b+1)<<SHIFT)-1})" for a,b in ranges]
    check=table("SELECT source_id FROM gaiadr4.vari_eclipsing_binary WHERE "+" OR ".join(tests),"ids4")
    # Some binary solutions have astrometry only in the wider DR4 tables.
    # A second ID query catches these before spatial matching.
    assert check.source_id.is_unique and set(x.source_id)<=set(check.source_id)
    x["main_catalogue"]=True
    missing=sorted(set(check.source_id)-set(x.source_id))
    if missing:
        ids=",".join(missing)
        sql=("SELECT s.source_id,s.ra,s.dec,p.phot_g_mean_mag,p.bp_rp,s.pmra,s.pmdec,"
             "s.ruwe,s.ipd_frac_multi_peak,s.in_gaia_source FROM gaiadr4.all_source_astrometry AS s "
             "LEFT OUTER JOIN gaiadr4.all_source_photometry AS p ON s.source_id=p.source_id "
             f"WHERE s.source_id IN ({ids})")
        rest=table(sql,"extra4").sort_values("source_id")
        assert rest.source_id.tolist()==missing and rest[["ra","dec"]].notna().all().all()
        assert rest.in_gaia_source.astype(str).str.lower().isin(["false","f","0"]).all()
        rest=rest.rename(columns={"in_gaia_source":"main_catalogue"})
        rest["main_catalogue"]=False
        x=pd.concat([x,rest],ignore_index=True).sort_values("source_id").reset_index(drop=True)
    print("Additional IDs outside gaia_source",len(missing))
    assert set(check.source_id)==set(x.source_id) and len(check)==len(x)
    closest=near(x,stars,"")
    x["ogle"]=closest.ogle
    x["kind"]=closest.kind
    x["area"]=closest.area
    x["selected"]=x.sep.le(.4)&x.next.gt(2)&x.mutual&x.ogle.isin(o.ogle)&closest.kind.isin(["C","NC"])
    x["roman_box"]=x.ra.between(79.30,81.26)&x.dec.between(-70.05,-69.06)
    g=near(o,x,"gaia_")
    o["dr4"]=g.source_id
    o["reason"]=np.select([o.kind.eq("CV"),o.gaia_sep.gt(.4),~o.ogle.eq(g.ogle),~g.mutual,g.next.le(2)],
                          ["cataclysmic","outside","reverse","multiple","crowded"],default="match")
    sel=o[o.reason.eq("match")]
    assert sel.dr4.is_unique and set(sel.dr4)==set(x.loc[x.selected,"source_id"])
    old=pd.read_csv(HERE/"space_roster.csv",dtype={"source_id":str})
    x["prior_match"]=x.ogle.isin(old.ogle)
    m=x[x.selected].copy()
    print(o.groupby(["area","reason"]).size().to_string())
    print("Matched",len(m),"DR3 overlap by name",m.prior_match.sum(),"Roman rectangle",m.roman_box.sum())
    print(pd.crosstab(m.area,pd.cut(m.phot_g_mean_mag,[0,15,16,17,18,19,25])))
    print("Additional clean matches",(~m.main_catalogue).sum())
    save(x.loc[~x.main_catalogue,["source_id","ra","dec","ogle","sep","selected"]],"additional4")
    o.loc[o.gaia_sep.gt(.4),"dr4"]=None
    save(o[["ogle","kind","dr4","gaia_sep","reason"]],"coverage4")
    save(m,"positions4")
    save(pd.DataFrame(SOURCES),"dr4_sources")


if __name__=="__main__":
    main()
