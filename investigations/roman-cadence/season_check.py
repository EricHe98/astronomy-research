"""Post-screen temporal cross-validation. Rediscover in early seasons, score late ones with no tuning."""
from archive import sample,series
from modes import *
from windows import read,save,HERE
import pandas as pd
import json

N=20000
SEED=459170


def support(k,f):
    t,y,e=series(k)
    h=epochs(t)
    years=np.unique(h)
    split=years[len(years)//2]
    train=h<split
    a,first=prepare(t[train],y[train],e[train],f)
    b,last=prepare(t[~train],y[~train],e[~train],f)
    out=dict(id=k,train=a["used"],test=b["used"],split=split)
    if first is None or last is None:
        out["status"]="short"
        return out,None
    p=Projection(first)
    peak=search(first,f,p,BANDS["target"])[0][1]
    _,beta,_=p.components(peak)
    direction=beta/np.linalg.norm(beta)
    q=Projection(last)
    # Fixed one-dimensional prediction. Keep the phase, frequency and sign from training.
    z=pair(q.t,peak)*q.sw[:,None]
    u=q.remove(z@direction)
    norm=u@u
    amp=u@q.y/norm
    err=np.sqrt(q.sse/(q.dof+2)/norm)
    signal=amp/err
    pieces=[]
    for year in np.unique(last[2]):
        j=last[2]==year
        # Contributions of both quadratures to the held-out matched filter.
        pieces.append((year,z[j].T@q.y[j]/(norm*err)))
    out.update(status="assessed",frequency=peak,train_amp=np.linalg.norm(beta),
               prediction=amp,error=err,score=signal,agreement=np.sign(signal))
    return out,(direction,pieces)


def run():
    s=read("optical").set_index("id")
    rows=[]
    # Shared season offsets preserve simultaneous instrumental structure across stars.
    rng=np.random.default_rng(SEED)
    delay={h:rng.uniform(-3.,3.,N) for h in range(-20,31)}
    null=np.full(N,-np.inf)
    for a in sample().itertuples():
        row,pairing=support(a.id,1/a.p)
        row["kind"]=a.type
        rows.append(row)
        if pairing is None:
            continue
        row["delta_freq"]=row["frequency"]-s.at[a.id,"freq"]
        direction,parts=pairing
        simulated=np.zeros(N)
        for h,c in parts:
            angle=2*np.pi*row["frequency"]*delay[h]
            simulated+=np.cos(angle)*(c@direction)+np.sin(angle)*(c[1]*direction[0]-c[0]*direction[1])
        row["beats"]=int(sum(simulated>=row["score"]))
        if a.type=="singlemode":
            null=np.maximum(null,simulated)
    q=pd.DataFrame(rows)
    q["all_beats"]=[sum(null>=a.score) if a.status=="assessed" else np.nan for a in q.itertuples()]
    q["family_tail"]=(q.all_beats+1)/(N+1)
    save(q,"season_confirmation")
    obj=dict(seed=SEED,draws=N,assessed_singles=int(((q.kind=="singlemode")&q.score.notna()).sum()),
             max_null=np.quantile(null,[.50,.90,.95,.99,.999,1]).tolist())
    (HERE/"season_null.json").write_text(json.dumps(obj,indent=2)+"\n")
    print(obj)
    print(q[q.kind=="singlemode"].nlargest(7,"score").round(6).to_string(index=False))
    print(q[q.kind=="multimode"][["id","score","delta_freq"]].round(5).to_string(index=False))


if __name__=="__main__":
    run()
