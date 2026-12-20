"""Look up the newer Gaia solutions only after the transit-score freeze."""
from hashlib import sha256
from census import HERE,SOURCES,pd,save
from epochs import read
from links import tap

FREEZE="ed6ab6446ed99ea1bf3dbc1e64db71072d0a5fe9"


def check_frozen():
    for k,expected in [
        ("scores","36b34198096640c7df78dae3d90b2bf4f782605a626b5799d212842889997c51"),
        ("variants","d663e143b3455acbf2cb4669677d88cd09bd30bc4a9c759016e6e02b3fd9c9d0")]:
        data=(HERE/(k+".csv")).read_bytes().replace(b"\r\n",b"\n")
        if sha256(data).hexdigest()!=expected:
            raise ValueError("Compare "+k+" with the frozen scores at "+FREEZE+" before using the external outcomes")


def main():
    check_frozen()
    ids=sorted(read("links").dr4.dropna())
    assert len(ids)==5534
    parts=[]
    for j in range(0,len(ids),100):
        sql=("SELECT source_id,frequency,frequency_error,global_ranking,model_type,"
             "frequency_rv_consistency_flag FROM gaiadr4.vari_eclipsing_binary "
             "WHERE source_id IN ("+",".join(ids[j:j+100])+")")
        d=tap("orbits.csv",sql)
        assert d.source_id.isin(ids[j:j+100]).all()
        parts.append(d)
        if j%500==0:
            print(j,len(d),flush=True)
    a=pd.concat(parts,ignore_index=True).sort_values("source_id")
    assert a.source_id.is_unique and a.frequency.gt(0).all()
    a.columns=["dr4","frequency4","frequency_error4","rank4","model4","rv_flag4"]
    a["period4"]=1/a.frequency4
    save(a,"orbits")
    save(pd.DataFrame(SOURCES),"orbit_sources")
    print("New solutions",len(a),"of",len(ids),flush=True)


if __name__=="__main__":
    main()
