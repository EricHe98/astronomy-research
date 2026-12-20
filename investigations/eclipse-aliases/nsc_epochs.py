"""All nearest sources within 1 arcsec and their closest field comparison."""
from noirlab import query
from census import pd,np,save,SOURCES
from cutouts import read
import re


def matches():
    q=read("nsc_fields")
    q=q[q["rank"].eq(0)&q.offset.le(1)].merge(
        q[q["rank"].eq(1)][["ogle","id","offset","ndet"]].rename(columns={"id":"other","offset":"sep2","ndet":"n2"}),
        on="ogle",how="left",validate="one_to_one")
    q["identity"]=q.offset.le(.4)&(q.sep2.gt(1)|q.sep2.isna())
    return q


def retrieve():
    q=matches()
    ids=sorted(set(q.id)|set(q.other.dropna()))
    assert all(re.fullmatch("[0-9]+_[0-9]+",k) for k in ids)
    cond=",".join("'"+k+"'" for k in ids)
    sql=("SELECT m.objectid,m.measid,m.ra,m.dec,m.exposure,m.ccdnum,m.filter,m.mjd,m.mag_auto,"
         "m.magerr_auto,m.mag_aper2,m.magerr_aper2,m.fwhm,m.flags,e.fwhm AS seeing,e.instrument,e.exptime "
         "FROM nsc_dr2.meas AS m LEFT JOIN nsc_dr2.exposure AS e ON m.exposure=e.exposure "
         f"WHERE m.objectid IN ({cond})")
    d=query(sql).sort_values(["objectid","mjd","measid"]).reset_index(drop=True)
    assert d.measid.is_unique and set(d.objectid)<=set(ids)
    return d


if __name__=="__main__":
    q=matches()
    d=retrieve()
    print(len(d),d.instrument.value_counts(dropna=False).to_dict(),flush=True)
    v=read("nsc_fields")
    v=v[v.id.isin(set(q.id)|set(q.other.dropna()))].copy()
    v["returned"]=v.id.map(d.groupby("objectid").size()).fillna(0)
    print("Count mismatches",len(v[v.returned!=v.ndet]),"of",len(v))
    save(v,"nsc_delivered")
    save(pd.DataFrame(SOURCES),"nsc_sources")
