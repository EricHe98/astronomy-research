"""Check the three named OGLE benchmarks in Fung's unreviewed Zenodo manuscript."""
from archive import series
from older_field import box
from historical import get
from modes import prepare,panels,test,aliases,epochs,solve,SID,pair
from scipy.optimize import minimize_scalar
from scan import population,process
from align import path,ARC
from stability import remove
from windows import *
import argparse

A="OGLE-LMC-DSCT-08808"
B="OGLE-LMC-DSCT-08872"
CAND="OGLE-LMC-DSCT-08847"
SOURCES=[A,B,CAND]
LEGACY={A:"LMC_SC6_558229",B:"LMC_SC6_429198",CAND:"LMC_SC6_408307"}
CAO={A:(80.453715,-69.52558),B:(80.535967,-69.527472),CAND:(80.501664,-69.650784)}
FILES={"measurements_and_audit.json":"4714bea00b7518535d22b6c158beee581defd793bea4ad436fb2f68b142e2d45",
       "roman-1018-lmc-dsct.pdf":"5fd48e798c7cf1f516d9d5467e599526e6bd510c276bd7628e2ea907d697bba4",
       "roman-1018-lmc-dsct_figure1.png":"8ef54dd56e52810d10d6d582e6767bbc185dcab28d1b81540a2196c1f1b77f10"}


def verify_sources():
    source="https://zenodo.org/records/25378230/files/"
    for name,digest in FILES.items():
        file=C/("fung-"+name)
        if not file.exists():
            r=requests.get(source+name+"?download=1",timeout=120)
            r.raise_for_status()
            assert sha256(r.content).hexdigest()==digest
            file.write_bytes(r.content)
        assert sha256(file.read_bytes()).hexdigest()==digest
    df=pd.read_csv(C/"cao-periodic_dsct_dateA_confirmed.csv")
    for key,(x,y) in CAO.items():
        assert ((abs(df.ra-x)<1.e-7)&(abs(df.dec-y)<1.e-7)).sum()==1


def options(s):
    # The paper only prints a ratio for 08808. Test both orientations with the OGLE primary.
    if s.id==A:
        return [("ground",s.f0,s.freq),("ratio",s.f0,s.f0/.7801),("inverse",s.f0,s.f0*.7801)]
    if s.id==B:
        return [("ground",s.f0,s.freq),("reported",1/.079755,1/.103168),
                ("reported_g",s.f0,1/.103168)]
    return [("catalogue",s.f0,None),("reported",1/.077763,None)]


def optical_inputs(s):
    a=next(read("targets").query("id==@s.id").itertuples())
    for band in ["I","V"]:
        yield "IV_"+band,"catalogue",True,"",series(s.id,band)
    for typ in ["dia2","psf2"]:
        for star,digest,(t,y,e) in get(typ,box(a)):
            yield "II_"+typ,star,star==LEGACY[s.id],digest,(t-2450000,y,e)


def local(p,d,f,g):
    # One half of the 12.3-day cycle ambiguity on either side. Search eight points per peak.
    h=.5/12.3
    x=np.linspace(g-h,g+h,int(np.ceil(16*h*np.ptp(d[0])))+1)
    scan=np.array([p[0].gain(u) for u in x])
    j=np.argmax(scan)
    best,power=p[0].refine(x[j],x[1]-x[0],(x[0],x[-1]))
    v=x[j] if power<scan[j] else best
    return v,len(x)


def ground(s):
    """Exact secondary tests plus explicitly searched (not fixed) narrow windows on OGLE-IV I."""
    rows=[]
    chosen={}
    for name,star,matched,digest,(t,y,e) in optical_inputs(s):
        for tag,f,g in options(s):
            if g is None:
                continue
            # Use the OGLE primary in ground records when a short Roman baseline has rounded it.
            if tag=="reported":
                continue
            info,d=prepare(t,y,e,f)
            base=dict(id=s.id,survey=name,star=star,matched=matched,sha256=digest,model=tag,primary=f,**info)
            if d is None:
                rows.append(dict(**base,status="insufficient"))
                continue
            panel=panels(d)
            cases=[("fixed",g,1)]
            if name=="IV_I":
                h,n=local(panel,d,f,g)
                chosen[tag]=h
                cases.append(("searched",h,n))
            else:
                cases.append(("I_local",chosen[tag],1))
            for test_type,v,n in cases:
                r=test(d,f,v,panel)
                rivals=aliases(d,f,v,panel)
                rows.append(dict(**base,status="fit",method=test_type,grid=n,**r,
                       **{k["alias"]+str(k["sign"]):k["relative"] for k in rivals}))
    return rows


def lightcurves(s,visit):
    """Every reference source, in the original two-arcsecond neighbourhood."""
    with np.load(path(s.id,visit)) as z:
        dist=np.linalg.norm(z["sky"]-unit(*CAO[s.id]),axis=1)*ARC
        inner=np.flatnonzero(np.isin(z["role"],["target","near"]))
        pick=inner[np.argmin(dist[inner])]
        for i in inner:
            t=z["time"]
            y,e=z["mag"][:,i],z["err"][:,i]
            ok=np.isfinite(y+e)
            meta=dict(id=s.id,visit=visit,row=int(z["row"][i]),nominal=z["role"][i]=="target",
                      cao=pick==i,dist_to_cao=dist[i],sep=z["sep"][i],ra=z["ra"][i],dec=z["dec"][i])
            yield meta,t[ok],y[ok],e[ok],np.flatnonzero(ok)


def compare(t,y,e,step,models,visit):
    """Use common weights and common time blocks for every pair of trial frequencies."""
    roman=visit in ("early","late")
    if roman:
        x=np.column_stack([np.ones(len(y)),t-t.mean()])
        groups=dict(half=np.floor(48*(t-t.min())),two=np.floor(12*(t-t.min())))
        if visit=="late":
            groups["repeat"]=step//108
    else:
        z=epochs(t)
        x=np.column_stack([z==a for a in np.unique(z)])
        groups={"season":z}
    w=np.clip((np.median(e)/e)**2,.25,4.)
    # Weights depend on published errors only, never on a preferred frequency.
    tasks=[]
    for name,f,g in models:
        for k in [0,-2,-1,1,2]:
            u,v=(f+k*SID,None) if g is None else (f,g+k*SID)
            a=np.column_stack([x,pair(t,u),pair(t,2*u),pair(t,3*u)])
            if v is not None:
                a=np.column_stack([a,pair(t,v)])
            tasks.append((name,k,u,v,a))
    rows=[]
    for style in (["ordinary","cycle"] if visit=="late" else ["ordinary"]):
        def one(a,ok,errors=False):
            b,signal,w0=a[ok],y[ok],w[ok]
            if style=="cycle":
                signal,b=remove(signal,b,t[ok],step[ok]%108,w0)
                b[:,0]=0.
            coef=solve(b,signal,w0)
            res=signal-b@coef
            mse=np.average(res**2,weights=w0)
            if not errors:
                return mse,coef
            df=len(signal)-b.shape[1]-(107 if style=="cycle" else 0)
            cov=np.linalg.pinv(b.T@(w0[:,None]*b))*(w0@res**2)/df
            return mse,coef,cov
        for name,k,f,g,a in tasks:
            mse,b,cov=one(a,np.ones(len(y),bool),True)
            sl=slice(x.shape[1],x.shape[1]+2) if g is None else slice(-2,None)
            d=dict(model=name,alias=k,f=f,g=g,style=style,rms=np.sqrt(mse),
                   amplitude=np.linalg.norm(b[sl]),n=len(t))
            # Signed advantage over the optical option, on the very same data.
            ref=tasks[0][-1]
            d["improvement"]=one(ref,np.ones(len(y),bool))[0]-mse
            d["reg"]=np.sqrt(np.trace(cov[sl,sl]))
            errors=[d["reg"]]
            shifts=[]
            for key,h in groups.items():
                if len(np.unique(h))<3:
                    continue
                beta=[]
                dif=[]
                for j in np.unique(h):
                    ok=h!=j
                    val,fit=one(a,ok)
                    beta.append(fit[sl])
                    dif.append(one(ref,ok)[0]-val)
                se=np.sqrt(np.var(beta,axis=0).sum()*(len(beta)-1))
                spread=np.std(dif)*np.sqrt(len(dif)-1)
                d[key+"_amp"]=se
                d[key+"_delta"]=spread
                d[key+"_min"]=min(dif)
                d[key+"_max"]=max(dif)
                errors.append(se)
                shifts.append(spread)
            d["amp_scale"]=max(errors+[.004 if roman else 0.]) if shifts else np.nan
            d["delta_scale"]=max(shifts) if shifts else np.nan
            rows.append(d)
    return rows


def best_primary(key,centre):
    t,y,e=series(key)
    ok=np.isfinite(t+y+e)&(e>0)&(e<=min(.5,4*np.median(e)))
    t,y,e=t[ok],y[ok],e[ok]
    h=epochs(t)
    a=np.column_stack([h==z for z in np.unique(h)])
    w=np.clip((np.median(e)/e)**2,.25,4.)
    def loss(f):
        x=np.column_stack([a,pair(t,f),pair(t,2*f),pair(t,3*f)])
        return w@(y-x@solve(x,y,w))**2
    grid=np.linspace(centre-.5/12.3,centre+.5/12.3,int(np.ceil(8*np.ptp(t)/12.3))+1)
    z=min(grid,key=loss)
    span=grid[1]-grid[0]
    result=minimize_scalar(lambda u:loss(z+u),bounds=(max(-span,grid[0]-z),min(span,grid[-1]-z)),
                           method="bounded",options={"xatol":1.e-11})
    return z+result.x


def run(ground_only=False):
    verify_sources()
    p=population()
    stars=p[p.id.isin(SOURCES)]
    data=[]
    tested=[]
    fixed=[]
    assert len(stars)==3
    for s in stars.itertuples():
        data.extend(ground(s))
        opt=options(s)
        if s.id==CAND:
            opt+=[(label+"_local",best_primary(s.id,f),None) for label,f,g in options(s)]
            for name,star,match,digest,(t,y,e) in optical_inputs(s):
                valid=np.isfinite(t+y+e)&(e>0)&(e<=min(.5,4*np.median(e)))
                if valid.sum()<100:
                    tested.append(dict(id=s.id,visit=name,row=star,nominal=match,sha256=digest,n=valid.sum()))
                    continue
                res=compare(t[valid],y[valid]-np.median(y[valid]),e[valid],None,opt,name)
                tested.extend(dict(id=s.id,visit=name,row=star,nominal=match,sha256=digest,**r) for r in res)
        if ground_only:
            continue
        for date in ["late","early"]:
            for name,f,g in options(s):
                if g is None:
                    continue
                near,_=process(s._replace(f0=f,freq=g),date)
                fixed.extend(dict(proposal=name,**row) for row in near)
            for meta,t,y,e,step in lightcurves(s,date):
                if len(t)<45 or np.ptp(t)*24<1:
                    tested.append(dict(**meta,n=len(t)))
                    continue
                # Retain all secondary tests in fixed. Run paired model differences at both
                # candidate identities, plus the complete 08847 neighbourhood for primary aliases.
                if meta["nominal"] or meta["cao"] or s.id==CAND:
                    tested.extend(dict(**meta,**r) for r in compare(t,y,e,step,opt,date))
    x=pd.DataFrame(data)
    d=pd.DataFrame(tested)
    print(x[x.matched&x.survey.eq("IV_I")][["id","model","method","freq","amplitude","vector_score"]].round(6).to_string(index=False))
    print(d[d.nominal.eq(True)&d.alias.eq(0)][["id","visit","model","style","rms","amplitude","amp_scale",
                     "improvement","delta_scale"]].round(7).to_string(index=False))
    if not ground_only:
        save(x,"fung_optical")
        save(d,"fung_comparisons")
        save(pd.DataFrame(fixed),"fung_fixed")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--ground",action="store_true")
    run(p.parse_args().ground)
