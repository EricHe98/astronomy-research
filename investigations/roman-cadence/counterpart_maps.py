"""Locate the varying light for four blank identifications without using a position prior in the fit."""
import argparse
from align import path
from counterpart_images import FOUR
from clockfit import design,pair
from sky import stack,nuisance,model,locate,jk,E,N
from windows import np,pd,read,save,C

FAKE=6.803


def coords(a,ra,dec):
    return np.stack([(ra-a.late_ra)*np.cos(np.deg2rad(a.late_dec)),dec-a.late_dec],axis=-1)*3600


def reference(a,v):
    wide=read("brightness").set_index("id").loc[a.id]
    rival=wide[v+"_wide"] if v=="late" or wide.status!="same" else np.nan
    with np.load(path(a.id,v)) as z:
        at=coords(a,z["ra"],z["dec"])
        i=np.flatnonzero(z["row"]==getattr(a,v+"_best_row")).item()
        d=np.linalg.norm(at-at[i],axis=1)
        ok=np.isin(z["role"],["near","target"])&(d>.45)&(d<1.25)
        if np.any(ok&(z["row"]==rival)):
            j=np.flatnonzero(ok&(z["row"]==rival)).item()
            rule="closest_covered"
        elif ok.any():
            use=np.flatnonzero(ok)
            j=use[np.argmax(z["flux0"][use])]
            rule="brightest"
        else:
            return at[i],np.nan_to_num(z["zp"]),dict(method="absent",available=False)
        trial=dict(method=rule,available=True,row=z["row"][j],east=at[j,0],north=at[j,1],
                   scale=.05*z["flux0"][i]/z["flux0"][j])
        return at[i],np.nan_to_num(z["zp"]),trial


def displaced(t,cube,a,trial,rows,anchor):
    if not trial["available"]:
        return [dict(**trial,model=key,passed=False) for key in ("pointing","field")]
    phase=(FAKE*t+.237)%1
    curve=1-2*abs(phase-.35)/np.where(phase<.35,.35,.65)
    rival=np.array([trial["east"],trial["north"]])
    mask=np.clip((.35-np.hypot(E-rival[0],N-rival[1]))/.14,0,1)
    sim=cube*(1+trial["scale"]*curve[:,None,None]*mask[None,:,:])
    checks=[]
    for tag,extra in zip(["pointing","field"],nuisance(rows,sim)):
        x=np.column_stack([design(t,a.f,FAKE),pair(t,a.g),extra])
        result,_,_=model(t,sim,x)
        xy,_,_=locate(result[0])
        diff=np.linalg.norm(xy[0]-xy[1])
        first=np.linalg.norm(xy[0]-anchor)
        fake=np.linalg.norm(xy[1]-rival)
        checks.append(dict(**trial,model=tag,n=len(t),f=a.f,fake=FAKE,primary_e=xy[0,0],primary_n=xy[0,1],
            test_e=xy[1,0],test_n=xy[1,1],primary_error=first,test_error=fake,sep=diff,
            passed=bool(first<.1 and fake<.1 and diff>.45)))
    return checks


def locate_source(a,v,jump):
    rows,_,cube=stack(v,jump,a.id)
    anchor,zp,trial=reference(a,v)
    t=(rows.hjd-rows.hjd.iloc[0]).to_numpy()
    assert len(t)==(648 if v=="late" else 216) and rows.step.tolist()==list(range(len(t)))
    cube*=10**(.4*zp[:,None,None])
    marks=[]
    changes=[]
    grids=dict(E=E,N=N,field_image=np.nanmedian(cube,axis=0),t=t)
    for tag,extra in zip(["pointing","field"],nuisance(rows,cube)):
        x=np.column_stack([design(t,a.f,a.g),extra])
        result,groups,n=model(t,cube,x,pointing_groups=True)
        pos,maps,stats=locate(result[0])
        grids[tag]=maps[0]
        grids[tag+"_used"]=n
        grids[tag+"_signed"]=maps[1]
        rec=dict(**stats[0],model=tag,n=len(t),condition=np.linalg.cond(x),anchor_e=anchor[0],anchor_n=anchor[1],
                 to_anchor=np.linalg.norm(pos[0]-anchor))
        off=1
        for unit,size in zip(["half","two","pointing"],groups):
            points=np.array([locate(r)[0][0] for r in result[off:off+size]])
            rec[unit+"_error"]=jk(points)
            for b,xy in enumerate(points):
                changes.append(dict(model=tag,unit=unit,group=b,east=xy[0],north=xy[1]))
            off+=size
        marks.append(rec)
    spread=np.hypot(*(marks[0][k]-marks[1][k] for k in ("east","north")))
    tests=displaced(t,cube,a,trial,rows,anchor)
    for r,test in zip(marks,tests):
        scale=max(.02,spread,r["half_error"],r["two_error"],r.get("pointing_error",0))
        passed=r["to_anchor"]<.10 and r["to_anchor"]+2*scale<.15 and r["rival_ratio"]<.75
        r.update(spread=spread,error=scale,location=passed,control=test["passed"],passed=passed and test["passed"])
    np.savez(C/f"link-{a.id[-5:]}-{v}-{int(jump)}.npz",**grids)
    for d in [marks,changes,tests]:
        for r in d:
            r.update(id=a.id,visit=v,jump=jump)
    return marks,changes,tests


def run(v):
    g=read("guide").merge(read("primary_checks").query("role=='optical'")[["id","f","g"]],on="id",validate="one_to_one")
    targets=g[g.id.isin(FOUR)]
    assert len(targets)==4
    tables=[[],[],[]]
    for a in targets.itertuples():
        for jump in [False,True]:
            results=locate_source(a,v,jump)
            for lst,values in zip(tables,results):
                lst.extend(values)
            print(a.id,v,jump,[(r["model"],round(r["to_anchor"],4),round(r["error"],4),
                  round(r["rival_ratio"],3),r["location"],r["control"]) for r in results[0]],flush=True)
    for tag,data in zip(["maps","omissions","displaced"],tables):
        save(pd.DataFrame(data),"counterpart_"+tag+"_"+v)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("visit",choices=["late","early"])
    run(parser.parse_args().visit)
