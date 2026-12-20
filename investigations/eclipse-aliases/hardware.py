"""Physical-pixel audit after the original control failure. See JOURNAL.md."""
from astropy.io import fits
from census import pd,save
from cutouts import read,location
from tess_rules import compare,controls


def geometry(t):
    rows=[]
    for a in t.itertuples():
        h=fits.getheader(location(a),1)
        assert h["1CRP5P"]==h["2CRP5P"]==h["1CDL5P"]==h["2CDL5P"]==1
        x,y=h["1CRV5P"],h["2CRV5P"]
        xc,yc=x+a.xc,y+a.yc
        rows.append(dict(column0=x,row0=y,target_column=xc,target_row=yc,
                         center_on=45<=xc<=2091 and 1<=yc<=2047,
                         full_on=x>=45 and x+10<=2091 and y>=1 and y+10<=2047))
    return pd.concat([t.reset_index(drop=True),pd.DataFrame(rows)],axis=1)


def main():
    results=[]
    intervals=[]
    deleted=[]
    scores=[]
    accounting=[]
    mask_tables=[]
    groups={}
    for name in ["control","remaining","pilot"]:
        t=geometry(read("sectors_"+name))
        mask_tables.append(t.assign(batch=name))
        groups[name]=t
    groups["combined"]=pd.concat([groups["control"],groups["remaining"]],ignore_index=True)
    for name in ["control","remaining","combined","pilot"]:
        d=groups[name]
        for mask in ["all","center_on","full_on"]:
            t=d.copy()
            if mask!="all":
                t["usable"] &= t[mask]
            keys=dict(batch=name,mask=mask)
            stats=dict(keys,entries=len(t),usable=int(t.usable.sum()),total=int(t.raw.sum()),
                       quality_kept=int(t.kept.sum()),retained=int(t.loc[t.usable,"kept"].sum()))
            accounting.append(stats)
            r,u,b=compare(t)
            if name!="pilot":
                s=controls(r).assign(**keys)
                scores.append(s)
                print(name,mask,s.correct.tolist(),s.false_wins.tolist(),s.passes.all(),flush=True)
            else:
                print(name,mask,r.loc[(r["sample"]=="all")&(r.trial=="A"),"passes"].tolist())
            results.append(r.assign(**keys))
            intervals.append(u.assign(**keys))
            deleted.append(b.assign(**keys))
    all_masks=pd.concat(mask_tables,ignore_index=True)
    save(all_masks[["ogle","sector","camera","ccd","batch","column0","row0","target_column",
                    "target_row","center_on","full_on","kept","A_amplitude","B_amplitude",
                    "A_snr","A_offset","median_aperture","background"]],"detectors")
    save(pd.DataFrame(accounting),"hardware_counts")
    verify=pd.concat(scores,ignore_index=True)
    save(verify,"hardware_controls")
    rules=pd.concat(results,ignore_index=True)
    for suffix,label,mask in [("original","control","all"),("fresh","remaining","full_on"),
                              ("full","combined","full_on")]:
        h=verify[verify.batch.eq(label)&verify["mask"].eq(mask)]
        assert len(h)==2
        rules["radius_"+suffix]=rules.position_scatter.clip(lower=max(.2,h.radius95.max()))
        rules["calibration_"+suffix]=h.passes.all()
    save(rules,"hardware_rules")
    save(pd.concat(intervals,ignore_index=True),"hardware_limits")
    save(pd.concat(deleted,ignore_index=True),"hardware_deletions")


if __name__=="__main__":
    main()
