"""Post-screen comparison for OGLE-LMC-DSCT-08358. Separate harmonics from cross terms."""
from physical import periods
from context import compare
from images import SECOND
from shapes import model
from cross_terms import cadence
from phase import clocks
from scan import population,frequencies
from transfer import curve,forecast,measurements
from windows import read,save,np,pd

PREFIX="other_"
MODELS=("primary","screen","harmonics","coupled")


def interaction():
    rows=[]
    all_terms=[]
    for survey in ["OGLE-IV","OGLE-II","late","early"]:
        weights=["formal","equal"]
        if survey in ("late","early"):
            weights.append("jitter")
        if survey=="late":
            weights.append("cycle")
        for form in ["pair2","coupled"]:
            for policy in weights:
                coeff,_=model(survey,form,policy,SECOND)
                all_terms.extend(coeff)
    table=pd.DataFrame(all_terms)
    save(table,PREFIX+"terms")
    for (survey,k),q in table.groupby(["data","component"]):
        a=q[(q.model=="coupled")&(q.weight=="formal")]
        assert len(a)==1
        v=a.iloc[0]
        shift=np.max(np.hypot(q.cosine-v.cosine,q.sine-v.sine))
        err=max(shift,q.error.max())
        rows.append(dict(data=survey,component=k,frequency=v.frequency,amplitude=v.amplitude,
                         minimum=q.amplitude.min(),maximum=q.amplitude.max(),
                         max_error=q.error.max(),weight_and_waveform=shift,scale=err,
                         weakest_score=q.amplitude.min()/err))
    p=pd.DataFrame(rows)
    save(p,PREFIX+"joint")
    print(p[p.component.isin(["sum","difference","f","g"])].round(5).to_string(index=False))
    save(pd.DataFrame(cadence("early",SECOND)+cadence("late",SECOND)),PREFIX+"cadence")


def prediction():
    s=next(population().query("id==@SECOND").itertuples())
    f,g=frequencies(s)
    train=curve(SECOND,"late",SECOND)
    test=curve(SECOND,"early",SECOND)
    t,y,e,step=test
    results=[]
    for visit in ("early","late"):
        a=measurements(s,visit)
        results.append(a.to_dict())
    save(pd.DataFrame(results),PREFIX+"visits")
    pred=lambda **kw:forecast(train,test,f,g,modes=MODELS,**kw)
    q=pred()
    roc=pd.DataFrame(dict(step=step,hours=24*(t-t[0]),observed=y,
                          **{k:v[1] for k,v in q.items()}))
    sets={"train":[pred(skip=a) for a in np.unique(train[-1]//108)]}
    for key,h in [("half",.5),("two",2)]:
        group=np.floor((t-t.min())*24/h)
        sets[key]=[pred(omit=group==a) for a in np.unique(group)]
    for name in MODELS:
        # Forecast bands include training spread and response to refitting the test baseline.
        # The baseline intercept and slope are the only terms estimated on the test sequence.
        scales=[]
        for key,seq in sets.items():
            stack=[]
            for j,d in enumerate(seq):
                if key=="train":
                    stack.append(d[name][1])
                else:
                    group=np.floor((t-t.min())*24/(.5 if key=="half" else 2))
                    use=group!=np.unique(group)[j]
                    diff=d[name][1]-q[name][1][use]
                    # A change of test baseline is linear at every held-out time.
                    stack.append(q[name][1]+np.polyval(np.polyfit(t[use],diff,1),t))
            scales.append(np.std(stack,axis=0)*np.sqrt(len(seq)-1))
        roc[name+"_err"]=np.maximum.reduce([np.full(len(y),.004*.4*np.log(10)),*scales])
    save(roc,PREFIX+"predictions")
    save(pd.DataFrame([dict(model=k,n=len(t),rms=np.sqrt(v[0])) for k,v in q.items()]),PREFIX+"performance")
    comparisons=[]
    for a,b in [("primary","screen"),("screen","harmonics"),("harmonics","coupled"),("primary","coupled")]:
        change=lambda fit:fit[a][0]-fit[b][0]
        info=dict(baseline=a,extended=b,rms_before=np.sqrt(q[a][0]),rms_after=np.sqrt(q[b][0]),
                  mse_improvement=change(q))
        err=[]
        for k,seq in sets.items():
            v=np.array([change(u) for u in seq])
            info[k+"_low"]=v.min()
            info[k+"_scale"]=np.std(v)*np.sqrt(len(v)-1)
            err.append(info[k+"_scale"])
        info["scale"]=max(err)
        info["score"]=change(q)/max(err)
        comparisons.append(info)
    p=pd.DataFrame(comparisons)
    save(p,PREFIX+"comparison")
    print(p.round(6).to_string(index=False))


if __name__=="__main__":
    periods(SECOND,PREFIX)
    compare(SECOND,PREFIX)
    interaction()
    clocks(SECOND,PREFIX)
    prediction()
