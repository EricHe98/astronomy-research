"""Real pulsators as adverse controls. Use the two preselected adjacent-band peaks."""
from scan import population,process
from windows import read,save,pd,np


def probe(a,band,peaks):
    row=dict(id=a.id,band=band,central=a.freq,I_central=a.passes)
    if (a.id,band) not in peaks.index:
        return dict(row,status="no_frequency")
    test=peaks.loc[(a.id,band)]
    src=a._replace(freq=test.freq,passes=test.passes)
    near,_=process(src,"late")
    t=next(r for r in near if r["role"]=="target")
    d=dict(**row,I_score=test.score,I_side=test.passes,**{k:t.get(k) for k in [
        "status","g","n","hours","primary","primary_score","second","second_err","second_score",
        "max_daily","screen","comparisons","controls_max","controls_stronger"]})
    if d["hours"] is not None:
        d["cycles_to_centre"]=d["hours"]*abs(test.freq-a.freq)/24
        d["cycles_to_harmonic"]=d["hours"]*min(abs(test.freq-k*a.f0) for k in [1,2,3])/24
    return d


def run():
    stars=population().query("kind=='singlemode' and late==648")
    peaks=read("trials").set_index(["id","band"])
    assert peaks.index.is_unique
    rows=[]
    for i,a in enumerate(stars.itertuples(),1):
        for name in ["low","high"]:
            rows.append(probe(a,name,peaks))
        if i%25==0:
            print("done",i,flush=True)
    z=pd.DataFrame(rows)
    assert len(z)==390
    save(z,"sidebands")
    print(pd.crosstab(z.band,z.status))
    print(z[z.screen.eq(True)][["id","band","I_score","I_side","cycles_to_centre","cycles_to_harmonic",
                                "primary_score","second_score","max_daily"]].round(4).to_string(index=False))


if __name__=="__main__":
    run()
