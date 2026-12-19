"""Independent optical shape estimates. The period and epoch remain fixed."""
from inputs import np, pd, CACHE, read, save
from forecast import PHASES
from acquire import targets

BANDS_H = [(-2,-1.25),(-.4,.4),(1.25,2)]
KEYS = ["before","centre","after"]


def bands(delta):
    return [(delta>=a)&(delta<=b) for a,b in BANDS_H]


def contrast(before,centre,after):
    return 1-centre/np.minimum(before,after)


def load(name,old=False):
    a = np.loadtxt(CACHE/(("III_" if old else "I-")+name+".dat"), ndmin=2)
    if old:
        assert (a[:,0]<20000).all()
        a[:,0] += 2450000
    ok = np.isfinite(a).all(axis=1)&(a[:,2]>0)
    assert a.shape[1]==3 and np.all(a[ok,0]>2400000)
    return len(a),a[ok]


def group_median(f,season,multiplicity):
    # Exactly the median of the data after resampling WHOLE seasons.
    order = np.argsort(f)
    values = f[order]
    cumulative = np.cumsum(multiplicity[:,season[order]],axis=1,dtype=np.int32)
    n = cumulative[:,-1]
    lo = np.sum(cumulative<=((n-1)//2)[:,None],axis=1)
    hi = np.sum(cumulative<=(n//2)[:,None],axis=1)
    ok = n>0
    result = np.full(len(n),np.nan)
    result[ok] = .5*(values[lo[ok]]+values[hi[ok]])
    return result


def resample(flux, season, use, rng):
    if not all(g.sum()>=10 and len(np.unique(season[g]))>=3 for g in use):
        return [np.nan,np.nan,np.nan,0]
    n = int(season.max())+1
    counts = rng.multinomial(n,np.repeat(1/n,n),size=2000)
    z = contrast(*[group_median(flux[g],season[g],counts) for g in use])
    good = np.isfinite(z)
    value = contrast(*[np.median(flux[g]) for g in use])
    if good.sum()<1900:
        return [value,np.nan,np.nan,good.sum()]
    return [value,*np.quantile(z[good],[.025,.975]),good.sum()]


def position(delta,flux,season,rng):
    out = {}
    use = bands(delta)
    for name,g in zip(KEYS,use):
        out[name+"_n"] = int(g.sum())
        out[name+"_seasons"] = int(len(np.unique(season[g])))
        out[name] = np.median(flux[g]) if g.any() else np.nan
        first = season <= np.median(np.unique(season))
        for half,mask in [("old",first),("recent",~first)]:
            v = flux[g&mask]
            out[half+"_"+name] = np.median(v) if len(v)>=3 else np.nan
    for prefix,shift in [("",0),("minus30_",-.5),("plus30_",.5)]:
        vals = resample(flux,season,bands(delta-shift),rng)
        for label,value in zip(["drop","lower","upper","draws"],vals):
            out[prefix+label] = value
    out["floor"] = np.min([out[p+"lower"] for p in ("","minus30_","plus30_")])
    out["ceiling"] = np.max([out[p+"upper"] for p in ("","minus30_","plus30_")])
    return out


def main():
    dates = pd.concat([targets(v) for v in ["early","late"]],ignore_index=True)
    cases = dates.drop_duplicates("ogle").sort_values("ogle")
    notes = (CACHE/"ecl_remarks.txt").read_text(errors="replace").splitlines()
    results,log = [],[]
    legacy = set(read("old_photometry").ogle)
    for j,s in enumerate(cases.itertuples(),1):
        old = s.ogle in legacy
        survey = "III" if old else "IV"
        n,a = load(s.ogle,old)
        jd,mag,err = a.T
        flux = 10**(-.4*(mag-float(s.I)))
        seasons,group = np.unique(np.floor((jd-2455378.5)/365.25).astype(int),return_inverse=True)
        log.append(dict(ogle=s.ogle,survey=survey,total=n,usable=len(jd),seasons=len(seasons),first=jd.min(),last=jd.max(),
                        err50=np.median(err),remark=any(line.startswith(s.ogle) for line in notes)))
        for k,(label,f) in enumerate(PHASES.items()):
            u = (jd-s.T0)/s.P-f
            delta = (u-np.rint(u))*s.P*24
            rng = np.random.default_rng(1018+int(s.ogle.split("-")[-1])+k)
            results.append(dict(ogle=s.ogle,survey=survey,phase=label,**position(delta,flux,group,rng)))
        if j%100==0:
            print(j,flush=True)
    a = pd.DataFrame(log)
    save(a,"seasons")
    q = pd.DataFrame(results)
    assert len(q)==419*4 and not q.duplicated(["ogle","phase"]).any()
    save(q,"historical")
    print(a[["total","usable","remark"]].sum().to_dict())
    for v in ["early","late"]:
        d = dates[dates.visit.eq(v) & dates.primary].merge(q[q.phase.eq("primary") & q.survey.eq("IV")],on="ogle")
        print(v,"primary",len(d),"use",d["drop"].count(),"strong",(d["drop"]>=.05).sum(),
              "robust",(d.floor>=.05).sum(),"old nights",d["before_seasons"].median())


if __name__ == "__main__":
    main()
