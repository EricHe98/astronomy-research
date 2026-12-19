"""Repeat the initial catalogue choice, without redoing the photometry or replacing a failure."""
from align import Field,ARC,path,visits
from windows import np,pd,unit,read,save,C,sha256

KEY={"U":"no_landmark","M":"missing","A":"ambiguous","R":"radius","F":"quality",
     "C":"closer","S":"selected"}


def landmark(a):
    if not a.late_clear:
        return None
    with np.load(path(a.id,"late")) as z:
        index=np.flatnonzero(z["row"]==a.late_best_row).item()
        return z["sky"]+z["shift"][:,None,:],index


def identify(a,field,i,point,xy):
    nearby=field.tree.query_ball_point(xy,.35/ARC)
    clean=[k for k in nearby if not field.code[k]]
    win=min(clean,key=lambda k:np.linalg.norm(field.sky[k]-xy)) if clean else None
    row=int(field.row[win]) if win is not None else -1
    if i==0:
        assert row==(int(a.late_nominal_row) if np.isfinite(a.late_nominal_row) else -1)
    record=dict(id=a.id,step=i,choices=len(clean),row=row,
                ra=field.ra[win] if clean else np.nan,dec=field.dec[win] if clean else np.nan)
    if point is None:
        return dict(**record,reason="U")
    ref,j=point
    here=ref[i]
    if not np.isfinite(here[j]).all():
        return dict(**record,reason="M")
    idx=field.tree.query_ball_point(here[j],.08/ARC)
    if not idx:
        return dict(**record,reason="M")
    k=idx[0]
    if len(idx)!=1 or (np.linalg.norm(here-field.sky[k],axis=1)*ARC<=.08).sum()!=1:
        return dict(**record,reason="A")
    dist=ARC*np.linalg.norm(xy-field.sky[k])
    cause="R" if dist>.35 else "F" if field.code[k] else "S" if win==k else "C"
    return dict(**record,reason=cause,clock_row=field.row[k],sep=dist,code=field.code[k])


def choices():
    target=read("targets")[["id","ra","dec"]]
    pos=read("positions").merge(target,on="id",validate="one_to_one")
    full=pos[pos.late.eq(648)].sort_values("id")
    assert len(full)==201 and full.late_clear.notna().all()
    frames=visits().query("date=='late'").sort_values("step")
    rows=[]
    for sca,p in full.groupby("late_det"):
        stars=[(a,landmark(a),unit(a.ra,a.dec)) for a in p.itertuples()]
        for v in frames[frames.sca.eq(sca)].itertuples():
            field=Field(v)
            rows.extend(identify(a,field,v.step,pt,xy) for a,pt,xy in stars)
        print("finished detector",sca,flush=True)
    return full,pd.DataFrame(rows).sort_values(["id","step"])


def tabulate(full,z):
    assert len(z)==len(full)*648 and not z.duplicated(["id","step"]).any()
    out=[]
    for name,p in z.groupby("id"):
        assert p.step.tolist()==list(range(648))
        digest=sha256(p.to_csv(index=False,float_format="%.12g",lineterminator="\n").encode())
        out.append(dict(id=name,first=p.reason.iloc[0],empty=p.choices.eq(0).sum(),
                        one=p.choices.eq(1).sum(),multiple=p.choices.gt(1).sum(),
                        **{v:p.reason.eq(k).sum() for k,v in KEY.items()},
                        trace="".join(p.reason),sha256=digest.hexdigest()))
    cols=["id","kind","late_det","late_clear","late_sep","late_original","repeat",
          "lost_repeat","changed_detector","comparison"]
    q=full[cols].merge(pd.DataFrame(out),on="id",validate="one_to_one")
    assert (q.no_landmark.eq(648)==~q.late_clear.astype(bool)).all()
    save(q,"reference_stars")
    raw=C/"reference_rows.csv"
    z.to_csv(raw,index=False,float_format="%.12g",lineterminator="\n")
    joined=z.merge(q[cols],on="id",validate="many_to_one")
    joined["cycle"]=joined.step//108
    joined["picked"]=joined.reason.eq("S")
    joined["none"]=joined.choices.eq(0)
    joined["multi"]=joined.choices.gt(1)
    frames=[]
    summary=[]
    for name,p in [("full",joined),("distinct",joined[joined.late_clear.eq(True)]),
                   ("repeat",joined[joined.repeat]),("reserved",joined[joined.repeat&
                       joined.comparison.eq("reserved_detectors")]),
                   ("changed",joined[joined.repeat&joined.changed_detector]),
                   ("controls",joined[joined.kind.eq("multimode")])]:
        if p.empty:
            continue
        s=p.groupby("step")[["none","multi","picked"]].sum().reset_index()
        n=p.id.nunique()
        s["sample"]=name
        s["n"]=n
        if name in ("full","controls"):
            s["picked"]=np.nan
        frames.append(s)
        for col in ["none","multi","picked"]:
            if s[col].isna().all():
                continue
            g=p.groupby("cycle")[col].mean()
            h=p.groupby("late_det")[col].agg(["sum","size"])
            drop=(p[col].sum()-h["sum"])/(len(p)-h["size"])
            summary.append(dict(sample=name,metric=col,n=n,first=s[col].iloc[0],minimum=s[col].min(),
                      median=s[col].median(),maximum=s[col].max(),mean_fraction=p[col].mean(),
                      sequence_min=g.min(),sequence_max=g.max(),omit_min=drop.min(),omit_max=drop.max()))
    stats=pd.DataFrame(summary)
    save(pd.concat(frames),"reference_frames")
    save(stats,"reference_summary")
    print(stats.round(4).to_string(index=False))
    print(q[q.kind.eq("multimode")].drop(columns=["sha256","trace"]).to_string(index=False))


if __name__=="__main__":
    tabulate(*choices())
