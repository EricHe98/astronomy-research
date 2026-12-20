"""Replay the design pilot in the already studied field. No new observations."""
import io
from census import get,pd,save,SOURCES

AUDIT="https://raw.githubusercontent.com/EricHe98/roman-m13g/44b420de3e49335ae880d176417fee53af033eca/investigations/gaia-eclipse-audit/"


def earlier(key):
    f=get("earlier_"+key+".csv",AUDIT+key+".csv")
    return pd.read_csv(io.BytesIO(f),dtype={"source_id":str})


def main():
    v=earlier("field")
    i=earlier("processing")
    x=v[v.in_period&v.binary_sep.le(.4)&v.binary_next.gt(2)&v.variable_name.eq(v.binary_name)]
    r=x.merge(i[["source_id","ratio","coefficient_new","n_new"]],on="source_id",validate="one_to_one")
    z=r[["source_id","binary_name","period_ratio","compatible","global_ranking","ratio","coefficient_new","n_new"]].copy()
    assert len(z)==14 and z.compatible.sum()==3
    assert z.ratio.between(.8,1.2).sum()==11
    save(z,"pilot")
    save(pd.DataFrame(SOURCES),"pilot_sources")
    print(z.groupby("compatible")[["global_ranking","ratio","coefficient_new"]].median().round(4))
    print(z[z.ratio.between(.8,1.2)].compatible.value_counts())


if __name__=="__main__":
    main()
