"""Recover the four partial windows for an edge sensitivity analysis. Preserve the original anchor."""
from scan import population,process
from align import Field,align,calibrate,path,visits
from windows import *


def extend(a,block,frames):
    with np.load(path(a.id,block)) as store:
        z=dict(store)
    missed=np.flatnonzero(~z["inside"])
    # All frames remain on this detector, only the margin has changed.
    assert len(missed)==len(frames)-getattr(a,block)
    z["inside"][:]=True
    for i in missed:
        align(z,Field(frames[i]),i)
    # Undo any previous zero-point failure codes before recomputing repeated calibrators.
    # A frame with no registration stays unavailable and is still in the ledger.
    z["code"][(z["code"]==6)&np.isfinite(z["flux"])]=0
    calibrate(z)
    return z


def run():
    t=read("targets")
    x=visits()
    p=population()
    rows=[]
    fits=[]
    for block,n,total,count in [("late",648,140081,130635),("early",216,51375,49468)]:
        inside=block+"_inside"
        assert t[inside].sum()==total and t[block].sum()==count
        for a in t[t[inside]>t[block]].itertuples():
            window=getattr(a,block)
            geom=getattr(a,inside)
            base=dict(id=a.id,visit=block,inside=geom,interior=window,lost=geom-window,
                      reason="partial" if window else "no_interior_reference")
            rows.append(base)
            if window==0:
                continue
            sca=getattr(a,block+"_det")
            assert geom==n
            frames=list(x[(x.date==block)&(x.sca==sca)].sort_values("step").itertuples())
            assert len(frames)==n
            s=next(p[p.id==a.id].itertuples())
            z=extend(s,block,frames)
            for tag,data in [("interior",None),("with_edge",z)]:
                star=s if data is None else s._replace(**{block:n})
                near,_=process(star,block,data)
                for obj in near:
                    fits.append(dict(rule=tag,**obj))
    f=pd.DataFrame(fits)
    assert len(rows)==30 and len(f[f.role=="target"])==8
    save(pd.DataFrame(rows),"edge_losses")
    save(f,"edge_fits")
    print(f.loc[f.role=="target",["id","visit","rule","n","status","hours","primary","primary_err",
          "second","second_err","max_daily","screen"]].round(5).to_string(index=False))


if __name__=="__main__":
    run()
