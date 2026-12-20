"""Retrospective M13G audit. Never change the pilot or the frozen November inputs."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

import m13_reduce as reduction
import m13_stamps as stamps
from m13_orbit import design,fit
from m13_validation import localize,modulation_patch

ROOT = Path(__file__).resolve().parents[1]
E = ROOT/"evidence"
CACHE = ROOT/"scratch/m13g-october/data/cache/stamps"
LEDGER = E/"m13_october_selection.csv"
RESULT = E/"m13_october_full.json"


def rows(path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write(path,records):
    with path.open("w",newline="",encoding="utf-8") as f:
        w = csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def inputs():
    for name,sha in json.loads((E/"m13_method_sha256.json").read_text()).items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha,name
    pilot = {r["dataset"] for r in rows(E/"m13_G_10_lightcurve.csv")}
    original = sorted([r for r in rows(E/"m13_inventory.csv") if r["G"]=="1"
                       and r["optical_element"]=="F146" and r["exposure_start_time"].startswith("2026-10")],
                      key=lambda r:r["exposure_start_time"])
    header = {r["dataset"]:r for r in rows(E/"m13_headers.csv")}
    sampled = {r["fileSetName"] for r in original[::8]}
    assert len(pilot)==90 and len(sampled)==91 and pilot<sampled
    assert Counter(r["detector"] for r in original)=={"WFI02":722,"WFI03":4}
    assert len(set(r["fileSetName"] for r in original))==726
    for r in original:
        name = r["fileSetName"]
        h = header[name]
        r.update(version=h["version"],etag=h["etag"],sha=h["header_sha256"],
                 sample=int(name in sampled),pilot=int(name in pilot),time=float(h["bmjd_tdb_G"]))
    return original


def acquire(original,workers):
    stamps.CACHE = CACHE
    CACHE.mkdir(exist_ok=True,parents=True)
    def fetch(r):
        stamps.get_stamp(r,"G",97)
    with ThreadPoolExecutor(workers) as pool:
        for i,_ in enumerate(pool.map(fetch,original),1):
            if i%50==0:
                print(i,flush=True)


def audit(original):
    records,paths = [],[]
    for r in original:
        name = r["fileSetName"]
        path = CACHE/("G_97_"+name+".npz")
        phase = (r["time"]-reduction.T0)/reduction.PERIOD%1
        rec = dict(dataset=name,stride8=r["sample"],pilot_fit=r["pilot"],phase=f"{phase:.9f}",
                   x="",y="",decision="",planes_sha256="")
        records.append(rec)
        if not path.exists():
            marker = path.with_suffix(".edge")
            if not marker.exists():
                raise FileNotFoundError(f"Missing {name}, run with --fetch")
            x,y = map(float,marker.read_text().split())
            assert min(x,y,4087-x,4087-y)<48
            rec.update(x=round(x,3),y=round(y,3),decision="edge")
            continue
        with np.load(path) as f:
            m = json.loads(str(f["metadata"]))
            assert name==m["dataset"] and r["version"]==m["source_version"]
            assert r["etag"]==m["source_etag"].strip('"') and r["sha"]==m["header_sha256"]
            assert abs(m["bmjd_tdb"]-r["time"])<1e-7
            hasher = hashlib.sha256()
            for key in ("data","err","dq","dq2"):
                raw = f[key].tobytes()
                assert hashlib.sha256(raw).hexdigest()==m["cutout_sha256"][key]
                hasher.update(raw)
            rec.update(x=round(m["x"],3),y=round(m["y"],3),planes_sha256=hasher.hexdigest())
            if r["detector"]=="WFI03":
                rec["decision"]="other_detector"
                continue
            paths.append(path)
            if m["hga_move"]:
                rec["decision"]="antenna_motion"
            elif m["truncated"] or m["engineering"]!="OK":
                rec["decision"]="engineering"
    return records,sorted(paths)


def curve_file(label):
    return E/("m13_october_"+label+".csv")


def reduce(paths,label):
    cube,meta,plate = reduction.align(paths)
    ref = np.nanmedian(cube,axis=0)
    psf,stars = reduction.psf_template(ref)
    neighbors = reduction.peaks(ref,np.isfinite(ref))
    n = reduction.nuisance(cube,meta)
    z,groups = design(meta,n,"10")
    cs = reduction.orbit(meta)
    def series(x,y):
        return reduction.flux_series(cube,ref,psf,x,y,neighbors)
    h = reduction.HALF
    flux = series(h,h)
    result = fit(flux,z,cs,groups)
    control = [fit(series(x,y),z,cs,groups) for y in range(7,75,4)
               for x in range(7,75,4) if np.hypot(x-h,y-h)>8]
    control = [f for f in control if f]
    good = np.isfinite(flux)
    signal,error = modulation_patch({"cube":cube,"ref":ref},z,cs,groups,np.ones(len(meta),bool))
    center = localize(signal,error,psf,neighbors)
    phase = (np.array([m["bmjd_tdb"] for m in meta])-reduction.T0)/reduction.PERIOD%1
    alternate = fit(flux,np.column_stack([z,reduction.orbit(meta,period=reduction.PERIOD/2)]),cs,groups)
    loo = []
    for g in np.unique(groups):
        keep = groups!=g
        loo.append(fit(flux[keep],z[keep],cs[keep],groups[keep])["phase"])
    out = []
    for i,m in enumerate(meta):
        out.append(dict(dataset=m["dataset"],bmjd_tdb=m["bmjd_tdb"],exposure_s=m["effective_s"],
                        flux_uJy=flux[i] if good[i] else "",hour=int(groups[i]),
                        **{f"z{j}":f"{v:.12g}" for j,v in enumerate(z[i])}))
    write(curve_file(label),out)
    err_scale = [m["photom_err"]/m["photom"] for m in meta]
    stats = dict(registered=len(meta),primary=result,controls=len(control),
                 calibration_fraction=float(np.median(err_scale)),plate=plate.tolist(),
                 control_snr_mad=float(1.4826*np.median(np.abs(np.array([f["snr"] for f in control])
                                                            -np.median([f["snr"] for f in control])))),
                 signed_map=np.where(np.isfinite(signal),signal,None).tolist(),
                 controls_as_high=sum(f["snr"]>=result["snr"] for f in control),
                 psf_stars=stars,n_hours=len(loo),omit_one_hour_phase=[min(loo),max(loo)],
                 phase_counts=np.histogram(phase[good],bins=np.linspace(0,1,11))[0].tolist(),
                 centroid_raw_xy_pix=center.tolist(),fundamental_with_harmonic=alternate)
    return stats,{r["dataset"]:("fit" if r["flux_uJy"]!="" else "masked_flux") for r in out}


def compare(october,november):
    phase = (november["phase"]-october["phase"]+.5)%1-.5
    se = math.hypot(november["se_phase"],october["se_phase"])
    return dict(phase=phase,se_phase=se,minutes=phase*reduction.PERIOD*1440,
                se_minutes=se*reduction.PERIOD*1440,within_three_errors=abs(phase)<3*se)


def build(original):
    ledger,paths = audit(original)
    pilot = {r["dataset"] for r in ledger if r["pilot_fit"]}
    full,states = reduce(paths,"all")
    for r in ledger:
        if not r["decision"]:
            r["decision"] = states.get(r["dataset"],"registration")
    write(LEDGER,ledger)
    # Start again at the image level. No pilot reference, PSF or trends are reused.
    other,unused = reduce([p for p in paths if p.stem[5:] not in pilot],"complement")
    assert not pilot.intersection(unused)
    nov = json.loads((E/"m13_G_11_fit.json").read_text())["primary"]
    pilot_result = json.loads((E/"m13_G_10_fit.json").read_text())["primary"]
    report = dict(counts=dict(Counter(r["decision"] for r in ledger)),
                  pilot=pilot_result,full=full,complement=other,november=nov,
                  november_minus_full=compare(full["primary"],nov),
                  november_minus_complement=compare(other["primary"],nov))
    RESULT.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8",newline="\n")


def check(original):
    ledger = rows(LEDGER)
    assert [r["dataset"] for r in ledger]==[r["fileSetName"] for r in original]
    report = json.loads(RESULT.read_text())
    ids = {r["dataset"] for r in ledger if r["decision"]=="fit"}
    pilot = {r["fileSetName"] for r in original if r["pilot"]}
    assert Counter(r["decision"] for r in ledger)==report["counts"]
    for label,key in (("all","full"),("complement","complement")):
        d = rows(curve_file(label))
        selected = {r["dataset"] for r in d if r["flux_uJy"]}
        if label=="all":
            assert selected==ids
        else:
            assert selected==ids-pilot
        meta = [dict(bmjd_tdb=float(r["bmjd_tdb"]),effective_s=float(r["exposure_s"])) for r in d]
        z = np.array([[float(r[k]) for k in r if k.startswith("z")] for r in d])
        y = np.array([float(r["flux_uJy"] or "nan") for r in d])
        groups = np.array([int(r["hour"]) for r in d])
        fit0 = fit(y,z,reduction.orbit(meta),groups)
        for name in ("n","amp","phase","se_amp","se_phase"):
            assert abs(fit0[name]-report[key]["primary"][name])<1e-8
        print(label,fit0)
    assert all(int(r["pilot_fit"])==s["pilot"] and int(r["stride8"])==s["sample"]
               for r,s in zip(ledger,original))
    assert sum(int(r["pilot_fit"]) for r in ledger if r["decision"]=="fit")==90
    nov = json.loads((E/"m13_G_11_fit.json").read_text())["primary"]
    assert compare(report["full"]["primary"],nov)==report["november_minus_full"]
    print(report["counts"],report["november_minus_full"])


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--fetch",action="store_true",help="Fetch missing stamps and rebuild both reductions")
    p.add_argument("--cached",action="store_true",help="Rebuild both reductions from cached stamps")
    p.add_argument("--workers",type=int,default=8)
    args = p.parse_args()
    sample = inputs()
    if args.fetch:
        acquire(sample,args.workers)
    if args.fetch or args.cached:
        build(sample)
    check(sample)
