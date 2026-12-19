"""Independent public Roman analysis using the same observations. Keep every close match."""
from windows import *
HF="https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables/resolve/4cb0683ff2838b86e0657e09fce8caef86cb4100/"
def hf(f):
    p=C/("vishnu-"+Path(f).name)
    if not p.exists():
        r=requests.get(HF+f,timeout=100)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p


def run():
    p=hf("data/variables.parquet")
    x=pd.read_parquet(p)
    assert len(x)==4076
    t=read("targets")
    tree=cKDTree(unit(x.ra,x.dec))
    out=[]
    for a in t.itertuples():
        q=unit(a.ra,a.dec)
        for j in sorted(tree.query_ball_point(q,2/206265.)):
            v=x.iloc[j]
            d=np.linalg.norm(q-unit(v.ra,v.dec))*206264.806
            out.append(dict(id=a.id,interior=a.early+a.late>0,source=v.source_id,sep=d,
                within_half=d<=.5,F146=v.f146_ab_mag_median,period_h=v.ls_peak_period_d*24,
                amplitude=v.amplitude_mag,short=v.n_points_nov17,long=v.n_points_nov29_30))
    results=pd.DataFrame(out)
    save(results,"other_roman")
    print("SHA256",sha256(p.read_bytes()).hexdigest())
    print("With a match",results.query("within_half and interior").id.nunique())
    print(results[results.id.str.endswith(("08375","08620"))].to_string(index=False))


if __name__=="__main__":
    run()
