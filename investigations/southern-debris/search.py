"""Southern white dwarf debris search: SkyMapper DR4 and Gaia DR4 channels.

Stages are selected by argv; see REPRODUCE.md. Bulk data go to ./cache/.
All services are public and need no account.
"""
import concurrent.futures as cf, io, os, sys, time
import numpy as np, pandas as pd, requests

CACHE = "cache"; os.makedirs(CACHE, exist_ok=True)
SKY = "https://api.skymapper.nci.org.au/public/tap/sync"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"

def tap(sql, url=GAIA, timeout=600):
    r = requests.post(url, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql), timeout=timeout)
    r.raise_for_status(); return r.content.decode()

def batches(ids, n, fn, workers=6):
    chunks = [(i, ids[i:i+n]) for i in range(0, len(ids), n)]
    def one(args):
        i, c = args
        for a in range(5):
            try: return fn(i, c)
            except Exception as e: print("retry", i, repr(e)[:200], flush=True); time.sleep(5*(a+1))
        raise RuntimeError(i)
    with cf.ThreadPoolExecutor(max_workers=workers) as ex: return list(ex.map(one, chunks))

def sample():
    # Gentile Fusillo et al. 2021, Warwick table
    fn = f"{CACHE}/gf21.fits.gz"
    if not os.path.exists(fn):
        r = requests.get("https://warwick.ac.uk/fac/sci/physics/research/astro/research/catalogues/gaiaedr3_wd_main.fits.gz", timeout=900)
        open(fn, "wb").write(r.content)
    from astropy.table import Table
    x = Table.read(fn).to_pandas()
    x.columns = [c.strip() for c in x.columns]
    x = x.rename(columns={"source_id": "source_id"})
    x["source_id"] = x.source_id.astype(str)
    q = x[(x.dec < 5) & (x.Pwd > 0.75) & (x.phot_g_mean_mag < 19.5)]
    q.to_parquet(f"{CACHE}/sample.parquet", index=False)
    print(len(q), int((q.dec < -30).sum()))

def skymapper():
    x = pd.read_parquet(f"{CACHE}/sample.parquet"); ids = list(x.source_id)
    def master(i, c):
        s = tap("SELECT object_id,gaia_dr3_id1,gaia_dr3_dist1,raj2000,dej2000,ngood,g_psf,r_psf,i_psf,flags,class_star,cnt_gaia_dr3_15,catwise_id,nsc_dr2_id FROM dr4.master WHERE gaia_dr3_id1 IN (" + ",".join(c) + ")", SKY, 300)
        return pd.read_csv(io.StringIO(s), dtype={"gaia_dr3_id1": str})
    m = pd.concat(batches(ids, 400, master), ignore_index=True)
    m = m[m.gaia_dr3_dist1 < 2].sort_values(["gaia_dr3_id1", "gaia_dr3_dist1"]).drop_duplicates("gaia_dr3_id1")
    m.to_parquet(f"{CACHE}/sm_master.parquet", index=False); print("master", len(m))
    os.makedirs(f"{CACHE}/sm_phot", exist_ok=True)
    def phot(i, c):
        fn = f"{CACHE}/sm_phot/{i}.parquet"
        if os.path.exists(fn): return pd.read_parquet(fn)
        s = tap("SELECT object_id,image_id,filter,mag_psf,e_mag_psf,flux_psf,e_flux_psf,flags,imaflags,ccd,chi2_psf,class_star,ra_img,decl_img,use_in_clipped FROM dr4.photometry WHERE object_id IN (" + ",".join(c) + ")", SKY, 300)
        d = pd.read_csv(io.StringIO(s)); d.to_parquet(fn, index=False); return d
    d = pd.concat(batches([str(int(v)) for v in m.object_id], 300, phot), ignore_index=True)
    d.to_parquet(f"{CACHE}/sm_phot_all.parquet", index=False); print("photometry", len(d))
    def images(i, c):
        y = c[0]
        return pd.read_csv(io.StringIO(tap(f"SELECT image_id,night_mjd,date,exp_time,filter,img_qual,fwhm_mean,airmass,zp_rms FROM dr4.images WHERE night_mjd>={y} AND night_mjd<{y+400}", SKY, 300)))
    im = pd.concat(batches(list(range(56700, 59600, 400)), 1, images, 4)).drop_duplicates("image_id")
    im.to_parquet(f"{CACHE}/sm_images.parquet", index=False)
    screen()

def screen(nf=3, minnights=5):
    d = pd.read_parquet(f"{CACHE}/sm_phot_all.parquet")
    im = pd.read_parquet(f"{CACHE}/sm_images.parquet")[["image_id", "night_mjd", "date"]]
    d = d.merge(im, on="image_id", how="left")
    d = d[(d["flags"] == 0) & (d.imaflags == 0) & (d.e_mag_psf < 0.20) & (d.e_mag_psf > 0)
          & (d.chi2_psf < 10) & d.mag_psf.notna() & d["filter"].isin(list("griv"))].copy()
    d["n_f"] = d.groupby(["object_id", "filter"]).mag_psf.transform("size"); d = d[d.n_f >= nf].copy()
    d["dm"] = d.mag_psf - d.groupby(["object_id", "filter"]).mag_psf.transform("median")
    d["err"] = np.hypot(d.e_mag_psf, 0.02); d["w"] = 1/d.err**2; d["wdm"] = d.w*d.dm
    n = d.groupby(["object_id", "night_mjd"]).agg(date=("date", "median"), n=("dm", "size"), w=("w", "sum"),
        wdm=("wdm", "sum"), filters=("filter", lambda v: "".join(sorted(v)))).reset_index()
    n["dm"] = n.wdm/n.w; n["err"] = np.sqrt(1/n.w)
    n.to_parquet(f"{CACHE}/sm_nights.parquet", index=False)
    out = []
    for oid, q0 in n.groupby("object_id", sort=False):
        if len(q0) < minnights: continue
        q = q0.sort_values("date"); s = q.sort_values("dm", ascending=False)
        def win(W):
            best = (-9., 0., 0); t, dm, e = q.date.values, q.dm.values, q.err.values
            for i in range(len(q)):
                z = (t >= t[i]) & (t < t[i]+W)
                if z.sum() >= 2:
                    v = np.average(dm[z], weights=1/e[z]**2)
                    if v > best[0]: best = (float(v), float(t[i]), int(z.sum()))
            return best
        w30, w180 = win(30), win(180)
        out.append(dict(object_id=oid, n_nights=len(q), dm1=s.dm.iloc[0], date1=s.date.iloc[0],
            dm2=s.dm.iloc[1], dm3=s.dm.iloc[2], n_025=int((q.dm > 0.25).sum()), bright=q.dm.min(),
            mad=1.4826*np.median(abs(q.dm-np.median(q.dm))), w30=w30[0], w30_t=w30[1], w30_n=w30[2],
            w180=w180[0], span=q.date.max()-q.date.min()))
    s = pd.DataFrame(out)
    m = pd.read_parquet(f"{CACHE}/sm_master.parquet"); x = pd.read_parquet(f"{CACHE}/sample.parquet")
    s = s.merge(m[["object_id", "gaia_dr3_id1"]], on="object_id").merge(x, left_on="gaia_dr3_id1", right_on="source_id")
    s.to_parquet(f"{CACHE}/sm_screen.parquet", index=False)
    q = s[(s.dec < -30) & ((s.w30 > 0.17) | (s.dm1 > 0.32) | (s.dm2 > 0.17))]
    q.to_csv(f"{CACHE}/candidates_sm.csv", index=False)
    print(s.shape, "southern screened", len(s[s.dec < -30]), "candidates", len(q))

def gaia():
    x = pd.read_parquet(f"{CACHE}/sample.parquet"); x = x[x.dec < -30]
    def batch(i, c):
        fn = f"{CACHE}/vari_{i}.csv"
        if os.path.exists(fn): return pd.read_csv(fn, dtype={"source_id": str})
        s = tap("SELECT source_id,range_mag_g_fov,trimmed_range_mag_g_fov,skewness_mag_g_fov,num_selected_g_fov,mad_mag_g_fov,max_mag_g_fov,median_mag_g_fov,min_mag_g_fov,in_vari_eclipsing_binary FROM gaiadr4.vari_summary WHERE source_id IN (" + ",".join(c) + ")")
        open(fn, "w").write(s); return pd.read_csv(io.StringIO(s), dtype={"source_id": str})
    v = pd.concat(batches(list(x.source_id), 1000, batch), ignore_index=True).merge(x, on="source_id")
    v["dim"] = v.max_mag_g_fov - v.median_mag_g_fov; v["bright"] = v.median_mag_g_fov - v.min_mag_g_fov
    v.to_csv(f"{CACHE}/gaia_vari_south.csv", index=False)
    q = v[((v.dim > 0.25) & (v.mad_mag_g_fov < 0.08) & (v.bright < 0.3))
          | ((v.trimmed_range_mag_g_fov > 0.15) & (v.mad_mag_g_fov < 0.08) & (v.bright < 0.25) & (v.dim > 0.18))]
    q.to_csv(f"{CACHE}/candidates_gaia.csv", index=False); print(len(v), "variables,", len(q), "candidates")

def visit(sid):
    fn = f"{CACHE}/EPOCH_PHOTOMETRY_{sid}.csv"
    if not os.path.exists(fn):
        r = requests.get("https://gea.esac.esa.int/data-server/data", timeout=300, params=dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY", ID=sid, RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", VALID_DATA="false"))
        r.raise_for_status(); open(fn, "wb").write(r.content)
    return fn

def visits():
    ids = set()
    for fn in ("candidates_sm.csv", "candidates_gaia.csv"):
        if os.path.exists(f"{CACHE}/{fn}"): ids |= set(pd.read_csv(f"{CACHE}/{fn}", dtype={"source_id": str}).source_id)
    x = pd.read_parquet(f"{CACHE}/sample.parquet"); x = x[x.dec < -30]
    controls = list(np.random.default_rng(7).choice(x.source_id.values, 120, replace=False))
    open(f"{CACHE}/control_ids.txt", "w").write("\n".join(controls))
    with cf.ThreadPoolExecutor(max_workers=8) as ex: list(ex.map(visit, sorted(ids | set(controls))))
    print(len(ids), "candidates,", len(controls), "controls")

def injections():
    # SkyMapper: trapezoidal fades added to real southern nightly light curves
    s = pd.read_parquet(f"{CACHE}/sm_screen.parquet"); n = pd.read_parquet(f"{CACHE}/sm_nights.parquet")
    n = n[n.object_id.isin(set(s[s.dec < -30].object_id))]
    groups = [g.sort_values("date") for _, g in n.groupby("object_id") if len(g) >= 5]
    def metrics(t, dm, e):
        best = -9
        for i in range(len(t)):
            z = (t >= t[i]) & (t < t[i]+30)
            if z.sum() >= 2: best = max(best, np.average(dm[z], weights=1/e[z]**2))
        v = np.sort(dm)[::-1]; return v[0], v[1], best
    cand = lambda m: m[2] > 0.17 or m[0] > 0.32 or m[1] > 0.17
    shape_of = lambda t, start, dur: np.where(((t-start)/dur >= 0) & ((t-start)/dur <= 1),
        np.clip(np.minimum(((t-start)/dur)/0.2, (1-(t-start)/dur)/0.2), 0, 1), 0)
    rng = np.random.default_rng(11)
    for depth in (0.3, 0.6, 1.0):
        for dur in (30, 100, 300):
            rec = []
            for _ in range(3000):
                g = groups[rng.integers(len(groups))]; t = g.date.values
                start = rng.uniform(t.min()-dur/2, t.max()-dur/2) if t.max()-t.min() > dur else t.min()
                rec.append(cand(metrics(t, g.dm.values + depth*shape_of(t, start, dur), g.err.values)))
            print("skymapper", depth, dur, round(float(np.mean(rec)), 3))
    # Gaia: same experiment on randomly drawn southern controls
    curves = []
    for sid in open(f"{CACHE}/control_ids.txt").read().split():
        fn = f"{CACHE}/EPOCH_PHOTOMETRY_{sid}.csv"
        if os.path.getsize(fn) == 0: continue
        d = pd.read_csv(fn); d["mjd"] = d.g_obs_time + 55197
        d = d.dropna(subset=["g_mag"]).sort_values("mjd"); curves.append((d.mjd.values, d.g_mag.values))
    def gcand(m):
        med = np.median(m); dim, br = m.max()-med, med-m.min()
        mad = np.median(abs(m-med)); tr = np.quantile(m, .95)-np.quantile(m, .05)
        return (dim > 0.25 and mad < 0.08 and br < 0.3) or (tr > 0.15 and mad < 0.08 and br < 0.25 and dim > 0.18)
    print("gaia controls", len(curves), "candidate rate", float(np.mean([gcand(m) for _, m in curves])))
    rng = np.random.default_rng(13)
    for depth in (0.3, 0.6, 1.0):
        for dur in (30, 100, 300):
            rec = []
            for _ in range(3000):
                t, m = curves[rng.integers(len(curves))]
                rec.append(gcand(m + depth*shape_of(t, rng.uniform(t.min()-dur/2, t.max()-dur/2), dur)))
            print("gaia", depth, dur, round(float(np.mean(rec)), 3))

if __name__ == "__main__":
    dict(sample=sample, skymapper=skymapper, gaia=gaia, visits=visits, injections=injections)[sys.argv[1]]()
