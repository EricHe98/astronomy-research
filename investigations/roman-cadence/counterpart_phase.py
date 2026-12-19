"""Could an older ground-based clock predict the phase of the Roman pulse?"""
from modes import pair,prepare,solve
from archive import series
from counterpart_images import FOUR
from windows import read,save,np,pd

TAU=2*np.pi


def wrap(x):
    return (x+.5)%1-.5


def optical(a,jd):
    _,data=prepare(*series(a.id),a.f)
    t,y,h,_,w,_=data
    def one(ok):
        x=np.column_stack([*((h[ok]==k).astype(float) for k in np.unique(h[ok])),
                           *(pair(t[ok],freq) for freq in (2*a.f,3*a.f,a.g,a.f))])
        b=solve(x,y[ok],w[ok])
        return b[-2:]
    full=one(np.ones(len(h),bool))
    dropped=np.stack([one(h!=k) for k in np.unique(h)])
    norm=np.linalg.norm(full)
    phase=np.arctan2(full[1],full[0])/TAU
    scale=np.sqrt(np.var(dropped,axis=0).sum()*(len(dropped)-1))/(TAU*norm)
    days=jd-np.average(t,weights=w)
    grown=days*a.e*a.f**2
    predicted=wrap(phase+(7000-jd)*a.f)
    change=wrap(a.all_phase-predicted)
    cycle=wrap(a.cycle_phase-predicted)
    roman=a.error/(TAU*a.weakest)
    total=np.linalg.norm([scale,grown,roman,.001])
    return dict(id=a.id,n=len(t),seasons=len(dropped),amplitude=norm,i_phase=phase,days=days,period_scale=grown,
                i_scale=scale,ir_scale=roman,scale=total,predicted=predicted,observed=a.all_phase,
                cycle_phase=a.cycle_phase,shift=change,cycle_shift=cycle)


def centre(values):
    # Circular median, refining the cut about the observed minimum of the absolute deviation.
    u=np.asarray(values)
    at=u[np.argmin(np.abs(wrap(u[:,None]-u)).sum(1))]
    return wrap(at+np.median(wrap(u-at)))


def run():
    t=read("targets")
    jd=read("images_late").hjd.iloc[0]-2450000
    p=read("primary_checks").query("role=='optical'").merge(t[["id","e"]],on="id",validate="one_to_one")
    data=pd.DataFrame([optical(a,jd) for a in p.itertuples()])
    previous=read("position_prior")
    named=previous.loc[previous.release.eq("Cao")&previous.consistent&previous.named,"id"]
    data["named"]=data.id.isin(named)
    data["proposal"]=data.id.isin(FOUR)
    data=data.merge(read("guide")[["id","late_det","both","changed_detector"]],on="id",validate="one_to_one")
    ref=data[data.named]
    assert len(data)==117 and len(ref)==105 and not ref.proposal.any()
    typical=centre(ref["shift"])
    empirical=1.4826*np.median(abs(wrap(ref["shift"]-typical)))
    data["centre"]=typical
    data["empirical"]=empirical
    data["residual"]=wrap(data["shift"]-typical)
    data["alternative"]=wrap(data.cycle_shift-typical)
    data["adopted"]=np.maximum(data.scale,empirical)
    data["within"]=data.residual.abs()<=.25
    data["contradiction"]=(~data.within)&(data.adopted<.10)
    data["either_contradiction"]=data.contradiction|((data.alternative.abs()>.25)&(data.adopted<.10))
    save(data,"counterpart_phases")
    summary=[]
    for label,q in [("all",data),("named",ref),("proposed",data[data.proposal])]:
        z=data[data.id.isin(q.id)]
        for omit in [0]+sorted(ref.late_det.unique().tolist()):
            u=ref[ref.late_det!=omit]
            m=centre(u["shift"])
            scatter=1.4826*np.median(abs(wrap(u["shift"]-m)))
            good=abs(wrap(z["shift"]-m))<=.25
            summary.append(dict(sample=label,omit=omit,controls=len(u),centre=m,empirical=scatter,
                  n=len(z),consistent=good.sum(),precise=(np.maximum(z.scale,scatter)<.10).sum(),
                  contradiction=(~good&(np.maximum(z.scale,scatter)<.10)).sum()))
    out=pd.DataFrame(summary)
    save(out,"counterpart_phase_totals")
    print(out[out.omit==0].round(5).to_string(index=False))
    print(data[data.proposal].round(5).to_string(index=False))
    print(out.groupby("sample").agg({"centre":["min","max"],"empirical":["min","max"],"consistent":["min","max"]}))


if __name__=="__main__":
    run()
