"""Complete per-star and neighbour ledger. Keep the larger control fits in the cache."""
from align import *
from clockfit import assess, empirical, score


def frequencies(a):
    return a.f0, a.expected if a.kind=="multimode" else a.freq


def process(a,block,z=None):
    f,g=frequencies(a)
    sca=getattr(a,block+"_det")
    if z is None:
        with np.load(path(a.id,block)) as data:
            z=dict(data)
    row=dict(id=a.id,visit=block,sca=sca,kind=a.kind,old=a.prior_multiple,
             optical_gate=a.passes,window=getattr(a,block),anchor=int(z["anchor"]),
             choices=int(z["choices"]),f=f,g=g)
    ok=z["inside"]&np.isfinite(z["zp"])
    row.update(frames=int(ok.sum()),median_cal=np.median(z["ncal"][ok]) if ok.any() else 0)
    near=[]
    ctrl=[]
    for j in np.where(z["role"]!="cal")[0]:
        k=z["role"][j]
        sample=z["mag"][:,j]
        failure=np.bincount(z["code"][:,j],minlength=len(REASONS))
        assert (failure[0]==np.isfinite(sample).sum() and failure.sum()==len(sample)
                and len(sample)-failure[1]==row["window"])
        result=dict(**row,role=k,row=int(z["row"][j]),ra=z["ra"][j],dec=z["dec"][j],
                    sep=z["sep"][j],flux0=z["flux0"][j],**dict(zip(REASONS,failure)))
        if failure[0]:
            ok=np.isfinite(sample)
            result.update(flux=np.median(z["flux"][ok,j]),offset=np.median(z["match"][ok,j]))
        result.update(assess(z["time"],sample,z["err"][:,j],f,g))
        (ctrl if k=="control" else near).append(result)
    if not any(r["role"]=="target" for r in near):
        near.append(dict(**row,role="target",n=0,status="no_clean_match"))
    # Require comparable cadence. Do not discard variable stars in the control fields.
    full=[r for r in ctrl if r["status"]=="fit" and r["n"]>=.8*row["window"]]
    noise=empirical(pd.DataFrame(full))
    for r in near+ctrl:
        r.update(noise)
        score(r,noise)
    leader=next(r for r in near if r["role"]=="target")
    leader["controls_total"]=len(ctrl)
    tested=[r for r in full if "second_score" in r]
    leader["controls_screen"]=sum(r["screen"] for r in tested)
    leader["controls_max"]=max((r["second_score"] for r in tested),default=np.nan)
    leader["controls_stronger"]=sum(r["second_score"]>=leader.get("second_score",np.inf) for r in tested)
    return near,ctrl


def population():
    t=read("targets")
    q=read("optical")
    return q.merge(t[["id","early_det","late_det"]],on="id",validate="one_to_one").sort_values("id")


def output(block,sca):
    return SERIES/f"{block}-{sca}-fits.csv"


def scan(block,sca):
    p=population()
    p=p[p[block+"_det"]==sca]
    yes=[]
    no=[]
    for a in p.itertuples():
        near,ctrl=process(a,block)
        yes.extend(near)
        no.extend(ctrl)
        r=next(k for k in near if k["role"]=="target")
        print(a.id,r["n"],r["status"],*(round(r.get(k,np.nan),4) for k in
             ("primary","second","second_err","second_score","max_daily")),r["screen"],flush=True)
    if yes:
        pd.DataFrame(yes).to_csv(output(block,sca),index=False,float_format="%.12g",lineterminator="\n")
        pd.DataFrame(no).to_csv(SERIES/f"{block}-{sca}-controls.csv",index=False,
                                float_format="%.12g",lineterminator="\n")


def collect(block):
    p=population()
    scas=sorted(set(p[block+"_det"])-{0})
    led=pd.concat([pd.read_csv(output(block,s)) for s in scas],ignore_index=True)
    led=led.sort_values(["id","sep"])
    q=led[led.role=="target"].copy()
    assert len(q)==q.id.nunique()==(p[block]>0).sum()
    assert set(q.id)==set(p.loc[p[block]>0,"id"])
    save(q,"stars_"+block)
    save(led[led.role=="near"],"neighbours_"+block)
    inputs=pd.concat([pd.read_csv(SERIES/f"{block}-{s}.csv") for s in scas])
    assert len(inputs)==inputs.name.nunique()==len(scas)*(648 if block=="late" else 216)
    save(inputs,"catalogues_"+block)
    print(pd.crosstab(q.kind,q.status))
    print(pd.crosstab(q.kind,q.screen))
    print(q[q.screen|q.kind.eq("multimode")][["id","kind","old","optical_gate","n","primary",
        "second","second_err","second_score","max_daily","screen"]].round(4).to_string(index=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("block",choices=["early","late"])
    parser.add_argument("--sca",nargs="+",type=int,default=list(range(1,19)))
    parser.add_argument("--collect",action="store_true")
    args=parser.parse_args()
    if args.collect:
        collect(args.block)
    else:
        for sca in args.sca:
            scan(args.block,sca)
