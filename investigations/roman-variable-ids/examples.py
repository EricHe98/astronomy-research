"""Diagnostic light curves for the two phase misses and the unnamed neighbours."""
from types import SimpleNamespace
from inputs import np,pd,read,save,HERE
from acquire import EXTRA,full_targets
from forecast import ARC,unit
from lightcurves import calibrated,med,REASONS
from score import summarize,load_series
from secondary import LIMITS


def analyse(visit):
    pairs = read("all_pairs")
    pe = pairs[pairs.accepted & pairs.unnamed]
    ca = read("event_inventory")
    per = read("periodic_inventory")
    z = pe[["ogle","id"]].merge(ca[["id","ra","dec"]],on="id")
    lead = per[per.id=="RLMCV 01-037359"][["id","ra","dec"]].copy()
    lead["ogle"] = "OGLE-LMC-ECL-48481"
    cat = pd.concat([z,lead]).set_index("ogle")
    optical = pd.read_csv(HERE/"secondary_test.csv").set_index("ogle")
    a = full_targets(visit)
    log,detail,series,components = [],[],[],[]
    for s in a[a.ogle.isin([*EXTRA,*LIMITS])].itertuples():
        data = load_series(visit,s.ogle)
        t = data["hjd"]
        rows = np.isin(data["role"],["target","near"])
        flux,code,_ = calibrated(data,np.ones(len(t),bool))
        levels = med(flux,axis=0)
        k = None
        d = np.full(len(levels),np.nan)
        if s.ogle in cat.index:
            r = cat.loc[s.ogle]
            d = np.linalg.norm(data["sky"]-unit(r.ra,r.dec),axis=1)*ARC
            ok = np.flatnonzero(rows & (d<=.15))
            if len(ok):
                k = int(ok[np.argmin(d[ok])])
        nominal = np.flatnonzero(data["role"]=="target")
        ref = int(nominal[0]) if len(nominal) else -1
        for i in np.flatnonzero(rows):
            v = dict(visit=visit,ogle=s.ogle,row=data["row"][i],nearest=i==ref,
                     event_position=i==k,sep=data["sep"][i],event_sep=d[i],
                     ra=data["ra"][i],dec=data["dec"][i],typical=levels[i],n=len(t))
            for j,name in enumerate(REASONS):
                v[name+"_frames"] = int((code[:,i]==j).sum())
            components.append(v)
            if i==k or i==ref:
                for j,time in enumerate(t):
                    series.append(dict(visit=visit,ogle=s.ogle,row=data["row"][i],nearest=i==ref,
                        event_position=i==k,step=j,hjd=time,phase=((time-s.T0)/s.P)%1,
                        relative=flux[j,i]/levels[i],status=REASONS[code[j,i]]))
        centres = {"primary":s.primary_hjd,"half":s.half_hjd}
        if s.ogle in LIMITS:
            op = optical.loc[s.ogle]
            centres["optical_secondary"] = s.T0+s.P*(op.sec_phase+np.rint(((s.start+s.end)/2-s.T0)/s.P-op.sec_phase))
        if visit=="late" and s.ogle in set(pairs[pairs.accepted].ogle):
            centres["event"] = pairs[pairs.accepted & pairs.ogle.eq(s.ogle)].hjd.item()
        for label,mid in centres.items():
            a0 = dict(ogle=s.ogle,visit=visit,det=s.det,phase=label,centre=mid,P=s.P,I=s.I,optical_depth=s.depth1)
            fits = (mid>=s.start+2/24) and (mid<=s.end-2/24)
            if not fits:
                log.append(dict(**a0,status="window outside visit"))
                continue
            result,near = summarize(SimpleNamespace(**a0),data)
            for row in near:
                i = np.flatnonzero(data["row"]==row["row"]).item()
                row.update(event_sep=d[i],event_position=i==k)
            chosen = [r for r in near if r["event_position"]]
            if chosen:
                c = chosen[0]
                result.update(event_row=c["row"],event_sep=c["event_sep"],event_drop=c["corrected"],
                              event_hit=c["pass_3"])
            log.append(result)
            detail.extend(near)
    for name,rows in [("special",log),("component_tests",detail),("neighbourhoods",components),("examples",series)]:
        save(pd.DataFrame(rows),name+"_"+visit)
    summary = pd.DataFrame(log)
    show = summary[summary.status.ne("window outside visit")]
    print(visit,show.reindex(columns=["ogle","phase","status","drop","event_drop","event_hit"]).round(3).to_string(index=False))


if __name__=="__main__":
    for visit in ["early","late"]:
        analyse(visit)
