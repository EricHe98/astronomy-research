"""Phase transfer is separate from amplitude recovery. No ground phase is imposed on Roman."""
from shapes import model
from physical import extract,LEAD
from windows import *

TAU=2*np.pi


def wrap(x):
    return (x+.5)%1-.5


def phasor(row):
    return complex(row.cosine,row.sine)


def clocks(source=LEAD,prefix=""):
    stats=[]
    for name in ["OGLE-II","OGLE-IV","early","late"]:
        t,_,_,fg=extract(name,source)
        for kind in ["screen","coupled"]:
            for scheme in (["formal","equal"] if name.startswith("OGLE") else ["formal","equal","jitter"]):
                data,_=model(name,kind,scheme,source)
                q=pd.DataFrame(data).set_index("component")
                for key in ["f","g"]+(["sum","difference"] if kind=="coupled" else []):
                    a=q.loc[key]
                    phase=np.angle(phasor(a))/TAU
                    signal=a.amplitude
                    scale=a.error/(signal*TAU)
                    if key in ("sum","difference"):
                        u,v=q.loc["f"],q.loc["g"]
                        sign=1 if key=="sum" else -1
                        phase-=np.angle(phasor(v))/TAU+sign*np.angle(phasor(u))/TAU
                        # Conservative sum of scales because coefficient errors are correlated.
                        scale+=sum(1/(TAU*r.score) for r in (u,v))
                        contrast="combination"
                    else:
                        if name.startswith("OGLE"):
                            continue
                        # Express both Roman phases at the same time origin.
                        phase+=a.frequency*(t.mean()-11374.5)
                        contrast="Roman"
                    stats.append(dict(survey=name,model=kind,weight=scheme,component=key,contrast=contrast,
                                      amplitude=signal,error=a.error,score=a.score,phase=wrap(phase),scale=scale))
    q=pd.DataFrame(stats)
    save(q,prefix+"phases")
    out=[]
    p=q[q.contrast=="Roman"]
    for key,r in p.groupby("component"):
        s=r[r.survey=="early"].merge(r[r.survey=="late"],on=["model","weight"],suffixes=("_A","_B"))
        for a in s.itertuples():
            out.append(dict(component=key,model=a.model,weight=a.weight,
                        difference=wrap(a.phase_A-a.phase_B),scale=np.hypot(a.scale_A,a.scale_B),
                        amp_difference=a.amplitude_A-a.amplitude_B,
                        amp_scale=np.hypot(a.error_A,a.error_B)))
    z=pd.DataFrame(out)
    save(z,prefix+"phase_change")
    print(z.round(5).to_string(index=False))
    print(q[(q.contrast=="combination")&(q.weight=="formal")].round(5).to_string(index=False))


if __name__=="__main__":
    clocks()
