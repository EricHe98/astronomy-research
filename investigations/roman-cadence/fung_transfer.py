"""How well do the two proposed pulse pairs predict the other visit of 08808?"""
from fung import A,options
from scan import population
from cross_terms import cadence
from shapes import model
from transfer import curve,forecast
from other_case import MODELS
from phase import wrap,TAU
from windows import np,pd,save


def terms(trials):
    rows=[]
    sens=[]
    for data in ("OGLE-IV","OGLE-II","late","early"):
        weights=["formal","equal"]
        if data in ("late","early"):
            weights.append("jitter")
        if data=="late":
            weights.append("cycle")
        for tag,f,g in trials:
            for policy in weights:
                for form in ("pair2","coupled"):
                    stats,_=model(data,form,policy,A,(f,g))
                    rows.extend(dict(trial=tag,**r) for r in stats)
            if data in ("late","early"):
                sens.extend(dict(trial=tag,**r) for r in cadence(data,A,(f,g)))
    save(pd.DataFrame(sens),"fung_cadence")
    p=pd.DataFrame(rows)
    save(p,"fung_terms")
    out=[]
    for (trial,data,term),group in p.groupby(["trial","data","component"]):
        v=group.query("weight=='formal' and model=='coupled'").iloc[0]
        spread=np.max(np.hypot(group.cosine-v.cosine,group.sine-v.sine))
        scale=max(spread,group.error.max())
        out.append(dict(trial=trial,data=data,term=term,frequency=v.frequency,
                        amplitude=v.amplitude,smallest=group.amplitude.min(),largest=group.amplitude.max(),
                        shift=spread,scale=scale,worst_score=group.amplitude.min()/scale))
    df=pd.DataFrame(out)
    save(df,"fung_joint")
    print(df[df.term.isin(["sum","g"])].round(6).to_string(index=False))
    # Fit times in shapes.model are centred independently for each visit.
    by=[]
    for date in ("early","late"):
        t,*_=curve(A,date,A)
        z=p[p.data.eq(date)&p.component.isin(["f","g"])&p.weight.ne("cycle")].copy()
        z["phase"]=wrap(np.arctan2(z.sine,z.cosine)/TAU+z.frequency*t.mean())
        z["phase_err"]=z.error/(z.amplitude*TAU)
        by.append(z)
    keys=["trial","model","weight","component"]
    z=by[0].merge(by[1],on=keys,suffixes=("_short","_long"),validate="one_to_one")
    z["change"]=wrap(z.phase_short-z.phase_long)
    z["scale"]=np.hypot(z.phase_err_short,z.phase_err_long)
    save(z[keys+["phase_short","phase_long","change","scale","score_short","score_long"]],"fung_phases")


def predict(trials):
    """Leave the amplitudes and phases from the long visit fixed. Fit the test trend only."""
    train,test=[curve(A,date,A) for date in ("late","early")]
    t,y,e,step=test
    def calculate(**kw):
        return {(name,form):v for name,f,g in trials
                for form,v in forecast(train,test,f,g,modes=MODELS,**kw).items()}
    ref=calculate()
    parts={"repeat":[calculate(skip=k) for k in np.unique(train[-1]//108)]}
    for tag,h in (("half",.5),("two",2)):
        group=np.floor((t-t.min())*24/h)
        parts[tag]=[calculate(omit=group==k) for k in np.unique(group)]
    out=[]
    for key,(mse,_) in ref.items():
        name,form=key
        family=form.split("+")[0].split("-")[0]
        for baseline in dict.fromkeys([("ground","primary"),("ground",family),(name,"harmonics")]):
            if baseline==(name,"harmonics") and family!="coupled":
                continue
            def change(fit):
                return fit[baseline][0]-fit[key][0]
            info=dict(trial=name,model=form,reference=baseline[0],null=baseline[1],n=len(t),
                      rms=np.sqrt(mse),rms_ref=np.sqrt(ref[baseline][0]),improvement=change(ref))
            scales=[]
            for group,sub in parts.items():
                changes=[change(one) for one in sub]
                info[group+"_err"]=np.std(changes)*np.sqrt(len(changes)-1)
                info[group+"_worst"]=min(changes)
                scales.append(info[group+"_err"])
            info["scale"]=max(scales)
            out.append(info)
    df=pd.DataFrame(out)
    save(df,"fung_predictions")
    print(df.query("reference=='ground' and null=='primary' and model in @MODELS")[
          ["trial","model","rms","improvement","scale"]].round(7).to_string(index=False))


if __name__=="__main__":
    trials=options(next(population().query("id==@A").itertuples()))
    terms(trials)
    predict(trials)
