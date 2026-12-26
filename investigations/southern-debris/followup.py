"""Four archival follow-up checks for the southern debris candidates.

The questions are whether the two main stars accrete in X-rays, whether
J2352-5459 has warm dust once its neighbours are fitted, whether DECam
data-quality masks or newer DECam frames change the story, and whether
Gaia's individual detectors see structure inside a fade visit. The wider
pass adds three eROSITA tiles (358144, 147135, and 104162), 2,083
SPHEREx cutouts across the three stars, Chandra, ASAS-SN, and Mosaic-2.
Downloads
land in a cache outside Git and every stage skips files it already has,
so an interrupted run resumes where it stopped.

Usage: python followup.py [cache_dir]
It writes followup.json next to this script and adds the data-quality
columns to decam.csv.
"""
import io, json, os, sys, time, warnings, zipfile
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256

import numpy as np, pandas as pd, requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from scipy import stats
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, spline_filter
from scipy.spatial.distance import cdist
from scipy.special import gammaincc, gammainccinv

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "cache", "followup")
TARGETS = {
    "J2352": dict(sid="6497287883844626688", ra=358.013537, dec=-54.983463,
                  dist=175.0, mass=0.53, radius=1.45, teff=9786.0, tile="358144"),
    "J0954": dict(sid="5411745104625657344", ra=148.694838, dec=-45.676872,
                  dist=170.0, mass=0.68, radius=1.27, teff=7975.0, tile="147135"),
    "J0646": dict(sid="5266565932888683904", ra=101.644102, dec=-71.131086,
                  dist=235.0, mass=0.55, radius=1.48, teff=9955.0, tile="104162"),
}
# The 23 cataclysmic variables and AM CVn systems within 150 pc in
# Rodriguez et al. (2025), Table 2: 0.2-2.3 keV luminosities, 10^30 erg/s.
CV_LX = np.array([5.02, 1.15, .18, 6.75, 1.32, 1.08, 2.66, 1.21, .34, .17, .47,
                  5.83, 21.87, .14, 16.22, 1.51, .71, 20.66, .34, 1.97, .29,
                  2.26, .84]) * 1e30



def cv_factor(observations, low=1e28):
    """CV likelihood relative to debris, integrating over one luminosity.

    Two telescopes watching the same star share a latent X-ray luminosity,
    so their Poisson terms belong inside one integral. Multiplying two
    separately averaged factors would let the star be faint twice over
    in two different ways.
    """
    def likelihood(luminosities):
        p = np.ones(len(luminosities))
        for n, bkg, counts_per_1e30 in observations:
            p *= stats.poisson.pmf(n, counts_per_1e30 * luminosities / 1e30 + bkg)
        return float(np.mean(p))
    numerator = (0.25 * likelihood(CV_LX)
                 + 0.75 * likelihood(np.logspace(np.log10(low), np.log10(3e29), 10000)))
    denominator = 1.0
    for n, bkg, _ in observations:
        denominator *= stats.poisson.pmf(n, bkg)
    return float(numerator / denominator)


def excess_rms(chi2, dof, typical_err):
    """Extra scatter the pooled chi2 still allows at 99% confidence."""
    ratio = chi2 / stats.chi2.ppf(0.01, dof)
    return float(typical_err * np.sqrt(max(0.0, ratio - 1)))


def query_path(stem, query, suffix):
    return os.path.join(CACHE, f"{stem}_{sha256(query.encode()).hexdigest()[:16]}{suffix}")

CACHE_FILES = {}


def cached(stem):
    return CACHE_FILES.get(stem, os.path.join(CACHE, stem + '.csv'))


def fetch(url, path, params=None, minimum=1000, digest=None, validate=None, headers=None, attempts=5):
    """Download one file unless a complete copy is already cached.

    Query responses carry a hash of the URL and parameters in their name,
    so changing a query can't silently reuse another query's answer.
    Archive files already named by MD5, source ID, or detector don't need
    it. HTTP 200 isn't enough either: the bytes have to look like the
    format the suffix promises before they enter the cache.
    """
    if params and any(k in params for k in ("QUERY", "POS", "ID")):
        root, suffix = os.path.splitext(path)
        path = f"{root}_{sha256(str((url, sorted(params.items()))).encode()).hexdigest()[:16]}{suffix}"
    if os.path.exists(path) and os.path.getsize(path) >= minimum:
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    for attempt in range(attempts):
        try:
            with requests.get(url, params=params, headers=headers, stream=True, timeout=(20, 90)) as r:
                r.raise_for_status()
                check = md5()
                with open(path + ".part", "wb") as f:
                    for block in r.iter_content(524288):
                        f.write(block); check.update(block)
            if os.path.getsize(path + ".part") < minimum:
                raise OSError("short download")
            if digest and check.hexdigest() != digest:
                raise OSError("md5 mismatch")
            head = open(path + ".part", "rb").read(4096)
            if path.endswith(".xml") and b"VOTABLE" not in head.upper():
                raise OSError("expected a VOTable")
            if path.endswith(".csv") and head.lstrip().startswith((b"<", b"{")):
                raise OSError("expected CSV, got an error page")
            # NOIRLab serves some Mosaic-2 frames as gzip under a .fits
            # name, which astropy reads happily; a clean replay caught it.
            if path.endswith((".fits", ".fits.fz")) and not head.startswith((b"SIMPLE", b"\x1f\x8b")):
                raise OSError("expected FITS")
            if path.endswith(".gz") and not head.startswith(b"\x1f\x8b"):
                raise OSError("expected gzip")
            if validate:
                validate(path + ".part")
            os.replace(path + ".part", path)
            return path
        except Exception:
            if attempt == attempts - 1:
                raise
            time.sleep(5 * (attempt + 1))


def fetch_many(jobs, workers=6):
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(lambda j: fetch(**j), jobs))


# Rodriguez et al. (2024) Eq. 1: a tenth of the boundary-layer power
# emerges, 30% lands in the eROSITA band, half the accretion power goes
# to the boundary layer, and epsilon_out = 0.5. Dropping either half
# would halve every accretion-rate limit.
MDOT_EFFICIENCY = 0.1 * 0.3 * 0.5 * 0.5


def csv_header_ok(content):
    """Check decoded text, as search.py does; bytes has no isidentifier."""
    if not content or content.lstrip().startswith((b"<", b"{")):
        return False
    try:
        header = content.splitlines()[0].decode()
    except UnicodeDecodeError:
        return False
    return "," in header or header.strip().isidentifier()


def post_csv(url, data, path):
    stem = os.path.splitext(os.path.basename(path))[0]
    path = query_path(stem, str(sorted(data.items())), ".csv")
    CACHE_FILES[stem] = path
    if os.path.exists(path) and os.path.getsize(path) > 20:
        return path
    for attempt in range(6):
        try:
            r = requests.post(url, data=data, timeout=180)
            if r.ok and csv_header_ok(r.content):
                os.makedirs(os.path.dirname(path), exist_ok=True)
                open(path, "wb").write(r.content)
                return path
        except requests.RequestException:
            pass
        time.sleep(15 * (attempt + 1))
    raise OSError(f"{url} kept failing")


def des_query(sql, path):
    def expected(q):
        if b"coadd_object_id" not in open(q, "rb").read(200):
            raise OSError("DES query didn't return the expected CSV")
    return fetch("https://datalab.noirlab.edu/query/query", path, minimum=200,
                 params=dict(sql=sql, ofmt="csv", profile="default",
                             **{"async": "False"}),
                 headers={"X-DL-AuthToken": "anonymous.0.0.anon_access"},
                 validate=expected)


def gaia_tap(sql, name):
    return post_csv("https://gea.esac.esa.int/tap-server/tap/sync",
                    dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
                    os.path.join(CACHE, name))


def clean(value):
    """Make numpy values JSON-safe without hiding missing data."""
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def download_fields():
    ids = ",".join(t["sid"] for t in TARGETS.values())
    cols = ("source_id,ra,dec,ref_epoch,parallax,parallax_error,pmra,pmdec,"
            "phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,ruwe")
    gaia_tap(f"SELECT {cols} FROM gaiadr4.gaia_source WHERE source_id IN ({ids})",
             "targets_gaia.csv")
    for t in TARGETS.values():
        gaia_tap("SELECT %s FROM gaiadr4.gaia_source WHERE 1=CONTAINS("
                 "POINT('ICRS',ra,dec),CIRCLE('ICRS',%s,%s,0.30)) "
                 "AND phot_g_mean_mag<20" % (cols, t["ra"], t["dec"]),
                 f"{t['sid']}_field.csv")
    t = TARGETS["J2352"]
    gaia_tap("SELECT %s FROM gaiadr4.gaia_source WHERE 1=CONTAINS("
             "POINT('ICRS',ra,dec),CIRCLE('ICRS',%s,%s,0.12))"
             % (cols, t["ra"], t["dec"]), "field_j2352.csv")
    # DES DR2 supplies the faint galaxies Gaia doesn't list.
    sql = ("select coadd_object_id,ra,dec,mag_auto_g,mag_auto_r,mag_auto_i,"
           "mag_auto_z,mag_auto_y,magerr_auto_g,magerr_auto_r,magerr_auto_i,"
           "magerr_auto_z,magerr_auto_y,extended_class_coadd,flags_i from "
           "des_dr2.main where ra between 357.960 and 358.067 and dec "
           "between -55.014 and -54.953")
    path = query_path("des_field", sql, ".csv")
    globals()["DES_FIELD"] = path
    des_query(sql, path)


EVENTS = {"J2352": (58200, 58750), "J0954": (58300, 58700), "J0646": (57700, 58000)}


def gaia_ccd(name="J2352"):
    """Per-detector photometry inside one star's fade visits."""
    t = TARGETS[name]
    ccd_path = fetch("https://gea.esac.esa.int/data-server/data",
          os.path.join(CACHE, f"gaia_EPOCH_PHOTOMETRY_CCD_{name}.csv"),
          params=dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD", ID=t["sid"],
                      RELEASE="Gaia DR4", DATA_STRUCTURE="DATAMODEL_GAIA",
                      FORMAT="csv", VALID_DATA="false"))
    errors = os.path.join(CACHE, "dr4-errors.zip")
    if not os.path.exists(errors):
        r = requests.get("https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/"
                         "Gaia_DR4/gaia-dr4-coefficients-for-photometric-"
                         "error-renormalization.zip", timeout=(30, 120))
        r.raise_for_status()
        assert sha256(r.content).hexdigest() == (
            "5f77c4e58643d855f63cd8d1894b8c5bfc169fa9c2eafd85fc6308885cb1fd3f")
        open(errors, "wb").write(r.content)
    with zipfile.ZipFile(errors) as z:
        (member,) = [s for s in z.namelist() if s.endswith("/AdditionalErrorsGccd.csv")]
        table = pd.read_csv(z.open(member))
    d = pd.read_csv(ccd_path)

    def arr(s, n=9):
        return np.stack([np.array([float(v) for v in x.strip("()").split(",")],
                                   float)[:n] if isinstance(x, str)
                         else np.full(n, np.nan) for x in s])

    time_, flux, err = arr(d.af_obs_time), arr(d.af_flux), arr(d.af_flux_error)
    mag, flags = arr(d.af_mag), arr(d.phot_ccd_proc_flags, 12)[:, 1:10]
    extra = np.interp(mag, table.gccd_mag, table.AdditionalFluxError,
                      left=np.nan, right=np.nan)
    err = np.hypot(err, np.nan_to_num(extra))
    mjd = np.nanmedian(time_, axis=1) + 55197
    lc = pd.read_csv(os.path.join(HERE, "lightcurves.csv"), dtype={"source_id": str})
    g = lc[(lc.source_id == t["sid"]) & (lc.survey == "GaiaG")]
    dm = np.array([g.dm.iloc[np.argmin(abs(g.mjd - x))]
                   if abs(g.mjd - x).min() < 0.01 else np.nan for x in mjd])
    # Bit 7 (128) is outlier rejection in the mean source photometry, so a
    # genuine fade sets it by itself. Keeping it isn't a detail: a strict
    # flags==0 cut deletes the deepest visit entirely.
    ok = np.isfinite(time_ + flux + err) & (err > 0) & np.isin(flags, [0, 128])
    ev = EVENTS[name]; base = (mjd < ev[0]) | (mjd > ev[1])
    scale = np.array([np.median(flux[base & ok[:, j], j]) for j in range(9)])
    rel = np.where(ok, flux / scale, np.nan)
    y = -2.5 * np.log10(rel)
    ye = 1.0857 * np.where(ok, err / scale, np.nan) / rel

    def visit(i):
        m = np.isfinite(y[i]); yy, ee = y[i, m], ye[i, m]
        tt = (time_[i, m] - np.nanmedian(time_[i])) * 86400
        w = 1 / ee**2; mean = np.average(yy, weights=w)
        a = np.column_stack([np.ones(len(yy)), tt / 60])
        cov = np.linalg.inv((a / ee[:, None]).T @ (a / ee[:, None]))
        coef = cov @ ((a / ee[:, None]).T @ (yy / ee))
        best = (0.0, 0.0, 0)
        detectors = np.where(m)[0]
        for n in (2, 3):  # contiguous detectors, with missing ones left missing
            for start in range(10 - n):
                inside = np.isin(detectors, np.arange(start, start + n))
                if inside.sum() != n:
                    continue
                if inside.all():
                    continue
                diff = (np.average(yy[inside], weights=w[inside])
                        - np.average(yy[~inside], weights=w[~inside]))
                se = np.sqrt(1 / w[inside].sum() + 1 / w[~inside].sum())
                if diff / se > best[0]:
                    best = (diff / se, diff, n)
        return dict(mjd=mjd[i], g_dm=dm[i], n_ccd=int(m.sum()), ccd_dm=mean,
                    ccd_err=np.sqrt(1 / w.sum()), rms=np.std(yy, ddof=1),
                    med_err=np.median(ee), chi2=float(np.sum(((yy - mean) / ee)**2)),
                    dof=len(yy) - 1, slope_mag_min=coef[1],
                    slope_err=np.sqrt(cov[1, 1]), box_z=best[0], box_dm=best[1],
                    box_n=best[2],
                    single_ccd=max((dict(ccd=int(detectors[j]),
                                         dm=float(yy[j] - np.average(yy[np.arange(len(yy)) != j],
                                                                      weights=w[np.arange(len(yy)) != j])),
                                         z=float((yy[j] - np.average(yy[np.arange(len(yy)) != j],
                                                                      weights=w[np.arange(len(yy)) != j]))
                                                 / np.hypot(ee[j], np.sqrt(1 / w[np.arange(len(yy)) != j].sum()))))
                                    for j in range(len(yy))), key=lambda q: abs(q["z"])),
                    span_s=float(tt.max() - tt.min()),
                    ccd_dm_each=[None if not np.isfinite(v) else round(float(v), 3)
                                 for v in y[i]])

    rows = pd.DataFrame([visit(i) for i in range(len(d)) if ok[i].sum() >= 4])
    rows = rows.sort_values("mjd").reset_index(drop=True)

    def summary(q):
        return dict(n_visits=len(q), chi2=float(q.chi2.sum()), dof=int(q.dof.sum()),
                    chi2_dof=float(q.chi2.sum() / q.dof.sum()),
                    p_chi2=float(stats.chi2.sf(q.chi2.sum(), q.dof.sum())),
                    median_chi2_dof=float(np.median(q.chi2 / q.dof)),
                    median_rms=float(q.rms.median()),
                    median_err=float(q.med_err.median()),
                    max_box_z=float(q.box_z.max()), max_box_dm=float(q.box_dm.max()))

    fade = rows[(rows.g_dm > 0.08) & rows.mjd.between(*ev)]
    quiet = rows[(rows.mjd < ev[0]) | (rows.mjd > ev[1])]
    # How much extra intra-transit scatter could the fade visits still hide?
    # Scale their errors until the pooled chi2 sits at its 1st percentile.
    excess = excess_rms(fade.chi2.sum(), fade.dof.sum(), fade.med_err.median())
    return dict(
        n_transits=len(d), n_usable_visits=len(rows),
        n_ccd_readings=int(ok.sum()), flag128_readings=int((flags[ok] == 128).sum()),
        baseline=summary(quiet), fade=summary(fade),
        excess_rms_99_mag=float(excess),
        fade_visits=fade.round(4).to_dict("records"),
        deepest=rows.loc[rows.g_dm.idxmax()].to_dict(),
        visits=rows.drop(columns="ccd_dm_each").round(4).to_dict("records"))


def erass():
    """eRASS1 aperture counts and flux limits, as in investigations/gaia-j0952."""
    from astropy_healpix import HEALPix
    base = "https://heasarc.gsfc.nasa.gov/FTP/srg/data/erosita/erass1/obs/"
    jobs, names = [], []
    for t in TARGETS.values():
        if not t["tile"]:
            continue
        for band in ("024", "023"):
            for kind, group in (("UpperLimitTab", "UPP"), ("Image", "EXP"),
                                ("ExposureMap", "DET")):
                name = f"em01_{t['tile']}_{band}_{kind}_c010.fits.gz"
                names.append(name)
                jobs.append(dict(url=f"{base}{t['tile'][3:]}/{t['tile'][:3]}/"
                                     f"{group}_010/{name}",
                                 path=os.path.join(CACHE, name), minimum=100000))
    fetch_many(jobs, workers=4)
    # Catalogue neighbours first: a source inside the aperture would change
    # what the counts mean.
    cones = {}
    for target_name, t in TARGETS.items():
        cones[target_name] = {}
        for table in ("erass1main", "erass1hard"):
            query = (f"SELECT * FROM {table} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
                     f"CIRCLE('ICRS',{t['ra']},{t['dec']},0.03333333333))")
            path = fetch("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync",
                         query_path(f"{table}_{target_name}", query, ".xml"),
                         params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable",
                                     QUERY=query),
                         validate=lambda p: Table.read(p, format="votable"))
            found = Table.read(path, format="votable")
            rows = []
            if len(found):
                sep = SkyCoord(t["ra"], t["dec"], unit="deg").separation(
                    SkyCoord(np.array(found["ra"]), np.array(found["dec"]), unit="deg")).arcsec
                rows = [dict(name=str(found["name"][j]), sep_arcsec=float(sep[j]))
                        for j in range(len(found))]
            cones[target_name][table] = rows
    hp = HEALPix(nside=65536, order="nested", frame="icrs")
    out = dict(catalogue_sources_within_2arcmin=cones, targets={},
               sha256={n: sha256(open(os.path.join(CACHE, n), "rb").read()).hexdigest()
                       for n in names if "UpperLimitTab" in n})
    for name, t in TARGETS.items():
        if not t["tile"]:
            continue
        c = SkyCoord(t["ra"], t["dec"], unit="deg")
        points = [c] + list(c.directional_offset_by(np.arange(8) * 45 * u.deg,
                                                     3 * u.arcmin))
        ids = [int(hp.skycoord_to_healpix(s)) for s in points]
        rec = dict(tile=t["tile"], galactic_l=float(c.galactic.l.deg),
                   galactic_b=float(c.galactic.b.deg), bands={})
        for band, label in (("024", "soft_0.2_2.3keV"), ("023", "hard_2.3_5keV")):
            path = os.path.join(CACHE, f"em01_{t['tile']}_{band}_UpperLimitTab_c010.fits.gz")
            with fits.open(path) as h:
                ecf, d = h[1].header["ECF"], h[1].data
                cells = d[np.isin(d["healpix"], ids)]
                found = {int(x["healpix"]): {k: x[k].item() for k in d.names}
                         for x in cells}
            rows = [found[k] for k in ids]
            a = rows[0]
            # Recompute Tubin-Arenas et al.'s Bayesian limit rather than
            # trusting the table: the two agree, which pins the band and
            # the enclosed-energy convention.
            shape, bkg = a["Counts"] + 1, a["Bkg_counts"]
            counts_ul = gammainccinv(shape, 0.0013 * gammaincc(shape, bkg)) - bkg
            rebuilt = counts_ul / (0.75 * a["Exposure"] * ecf)
            area = 4 * np.pi * (t["dist"] * 3.0856775814913673e18)**2
            band_rec = dict(
                counts=int(a["Counts"]), background=float(bkg),
                exposure_s=float(a["Exposure"]), ecf=float(ecf),
                flag_pos=int(a["Flag_pos"]), upper_limit=float(a["UL_B"]),
                upper_limit_source_map=float(a["UL_S"]),
                rebuilt_upper_limit=float(rebuilt),
                counts_upper_limit=float(counts_ul),
                luminosity_limit=float(a["UL_B"] * area),
                offsets_3arcmin=rows[1:])
            # The image is the independent check on the table's counts.
            for kind in ("Image", "ExposureMap"):
                p = os.path.join(CACHE, f"em01_{t['tile']}_{band}_{kind}_c010.fits.gz")
                with fits.open(p) as h:
                    w = WCS(h[0].header).celestial
                    x, y = map(float, w.world_to_pixel(c)); j, i = round(x), round(y)
                    yy, xx = np.mgrid[i - 30:i + 31, j - 30:j + 31]
                    r = c.separation(w.pixel_to_world(xx, yy)).arcsec
                    z = h[0].data[yy, xx].astype(float)
                    if kind == "Image":
                        band_rec["image_counts"] = {
                            f"r{a}": int(z[r < a].sum()) for a in (20, 30, 40, 50)}
                        band_rec["nearest_count_arcsec"] = (
                            float(r[z > 0].min()) if (z > 0).any() else None)
                        if band == "024":
                            att = h["CORRATT1"].data
                            pointing = SkyCoord(att["RA"], att["DEC"], unit="deg")
                            times = att["TIME"][c.separation(pointing).deg < 0.5]
                            groups = np.split(times, np.flatnonzero(np.diff(times) > 1000) + 1)
                            rec["scan_crossings_mjd"] = [
                                round(float(h[0].header["MJDREF"] + np.mean(g) / 86400), 3)
                                for g in groups if len(g)]
                    else:
                        band_rec["exposure_map_mean_s"] = float(z[r < 40].mean())
            rec["bands"][label] = band_rec
        soft = rec["bands"]["soft_0.2_2.3keV"]
        # Accretion rate on Rodriguez et al.'s Eq. 1, with both the
        # boundary-layer half and epsilon_out = 0.5 (0.0075 total).
        gm_r = 6.674e-8 * t["mass"] * 1.9885e33 / (t["radius"] * 6.378e8)
        rec["mdot_limit_msun_yr"] = float(
            soft["luminosity_limit"] / (MDOT_EFFICIENCY * gm_r) * 3.156e7 / 1.9885e33)
        rec["mdot_limit_if_all_xray"] = float(rec["mdot_limit_msun_yr"] * MDOT_EFFICIENCY)
        # How likely is an empty aperture if the star were the sort of
        # cataclysmic variable this could actually be? A quarter of the
        # weight goes to the measured 150 pc sample and three quarters to
        # a low-luminosity tail, because a star on the cooling sequence
        # that never outbursts isn't a random draw from that sample.
        absorb = 1.0  # neglected, not computed: local A_V is only 0.02-0.07
        k = soft["counts_upper_limit"] / soft["luminosity_limit"] / absorb
        bkg = soft["background"]
        n = soft["counts"]
        p_sample = float(np.mean(stats.poisson.pmf(n, k * CV_LX + bkg)))
        p_low = float(np.mean(stats.poisson.pmf(
            n, k * np.logspace(28, np.log10(3e29), 10000) + bkg)))
        rec["cv_likelihood"] = dict(
            absorption_factor=absorb, p_zero_measured_sample=p_sample,
            p_zero_low_tail=p_low, p_zero_debris=float(stats.poisson.pmf(soft["counts"], bkg)),
            factor=cv_factor([(soft["counts"], bkg, k * 1e30)]),
            factor_low_tail_1e27=cv_factor([(soft["counts"], bkg, k * 1e30)], low=1e27),
            counts_expected_at_1e30=float(k * 1e30 * absorb))
        out["targets"][name] = rec
    return out


def spx_scene(name="J2352"):
    t = TARGETS[name]
    pos = np.array([t["ra"], t["dec"]])
    arc = np.array([3600 * np.cos(np.deg2rad(t["dec"])), 3600])
    g = pd.read_csv(cached("field_j2352" if name == "J2352" else f"{t['sid']}_field"), dtype={"source_id": str})
    go = (g[["ra", "dec"]].values - pos) * arc; g["sep"] = np.linalg.norm(go, axis=1)
    d = pd.read_csv(globals().get("DES_FIELD", os.path.join(CACHE, "des_field.csv"))).replace(99., np.nan) if name == "J2352" else pd.DataFrame(columns=["ra", "dec", "mag_auto_i"])
    do = (d[["ra", "dec"]].values - pos) * arc if len(d) else np.empty((0, 2))
    d["sep"] = np.linalg.norm(do, axis=1) if len(d) else []
    d["gd"] = cdist(do, go).min(1) if len(d) else []
    rows = []
    target = g[g.source_id == t["sid"]]
    controls = g[(g.sep > 5) & (g.sep < 100)].nsmallest(3, "phot_g_mean_mag")
    rest = g[(g.sep < 110) & (g.phot_rp_mean_mag < (19.5 if name != "J0954" else 18.8))
             & ~g.source_id.isin(list(target.source_id) + list(controls.source_id))].sort_values("source_id")
    # Gaia TAP doesn't promise row order, so an unsorted scene reshuffles
    # followup.json on every clean replay even when nothing changed.
    for kind, frame in (("target", target), ("control", controls), ("gaia", rest)):
        for r in frame.itertuples():
            o = (np.array([r.ra, r.dec]) - pos) * arc
            rows.append(dict(kind=kind, id=str(r.source_id), x=o[0], y=o[1],
                             pmx=r.pmra / 1000 if np.isfinite(r.pmra) else 0,
                             pmy=r.pmdec / 1000 if np.isfinite(r.pmdec) else 0,
                             sep=np.linalg.norm(o)))
    # The scene is optical, not CatWISE: DES resolves the galaxies that a
    # 6-arcsecond infrared beam merges, and CatWISE is the measurement
    # under test rather than a source list.
    sel = d[(d.sep < 110) & (d.gd > 1.5)
            & ((d.mag_auto_i < 21.5) | (d.sep < 16))].sort_values("sep")
    for r in sel.itertuples():
        o = (np.array([r.ra, r.dec]) - pos) * arc
        rows.append(dict(kind="des", id=str(int(r.coadd_object_id)), x=o[0], y=o[1],
                         pmx=0, pmy=0, sep=np.linalg.norm(o)))
    if name == "J2352":
        rows.append(dict(kind="catwise", id="catwise2.6",
                         x=(358.013168 - t["ra"]) * arc[0],
                         y=(-54.982773 - t["dec"]) * arc[1], pmx=0, pmy=0, sep=2.6))
    known = np.vstack([go[g.phot_rp_mean_mag < 20], do[d.mag_auto_i < 23] if len(d) else np.empty((0, 2))])
    grid = np.mgrid[-64:65:4, -64:65:4].reshape(2, -1).T
    grid = grid[np.linalg.norm(grid, axis=1) < 66]
    dist = cdist(grid, known).min(1)
    for i in range(8):
        pt = grid[dist.argmax()]
        rows.append(dict(kind="blank", id=f"blank{i}", x=pt[0], y=pt[1],
                         pmx=0, pmy=0, sep=np.linalg.norm(pt)))
        dist = np.minimum(dist, np.linalg.norm(grid - pt, axis=1) * 0.8)
    return pd.DataFrame(rows), pos, arc


def spherex(name="J2352"):
    """Neighbour-fitted forced photometry, after j0413-debris/gas_spx.py.

    Two things differ, both forced by this field. Sources keep one flux
    per wavelength channel across every image in it, because the galaxies
    5-9 arcseconds away are too faint to constrain one image at a time.
    And each point-spread function is normalised by its full extent rather
    than by the part inside the cutout, since several cutouts end at a
    detector edge with the bright neighbour outside them.
    """
    t = TARGETS[name]
    urls = []
    for coll in ("dr1", "qr3"):
        path = fetch("https://irsa.ipac.caltech.edu/SIA",
                     os.path.join(CACHE, f"spx_{coll}.xml" if name == "J2352" else f"spx_{name}_{coll}.xml"),
                     params=dict(COLLECTION=f"spherex_{coll}",
                                 POS=f"circle {t['ra']} {t['dec']} 0.0004"))
        table = Table.read(path, format="votable", use_names_over_ids=True)
        urls += [str(u) for u in table["access_url"]]
    urls = sorted(set(urls))
    fetch_many([dict(url=u, params=dict(center=f"{t['ra']},{t['dec']}", size=0.055),
                     path=os.path.join(CACHE, "spx" if name == "J2352" else f"spx_{name}", u.split("/")[-1]),
                     minimum=100000) for u in urls], workers=8)
    S, pos, arc = spx_scene(name)
    off, pm = S[["x", "y"]].values, S[["pmx", "pmy"]].values

    def solve(a, b):
        cov = np.linalg.pinv(a.T @ a, hermitian=True, rcond=1e-10)
        x = cov @ (a.T @ b)
        return x, np.sqrt(np.maximum(0, cov.diagonal())), b - a @ x

    def extract(fname):
        with fits.open(fname, memmap=False) as h:
            hd = h[1].header; mjd = hd["MJD-AVG"]
            rec = dict(file=os.path.basename(fname), mjd=mjd,
                       det=int(hd["DETECTOR"]), status="quality")
            if any(hd[k] != "Pass" for k in ("L1DQAFLG", "L2DQAFLG")):
                return rec
            wc = WCS(hd, naxis=2)
            xy = wc.all_world2pix(pos + (off + pm * ((mjd - 57936.375) / 365.25)) / arc, 0)
            x, y = xy[0]
            xc, yc = x + 1 - hd["CRPIX1A"], y + 1 - hd["CRPIX2A"]
            tab = h["WCS-WAVE"].data[0]
            wl, bw = RegularGridInterpolator(
                (tab["Y"].astype(float), tab["X"].astype(float)), tab["VALUES"],
                bounds_error=False)([[yc + 1, xc + 1]])[0]
            if not np.isfinite(wl):
                return dict(rec, status="edge")
            rec.update(wl=float(wl), bw=float(bw))
            jac = np.diff(wc.all_pix2world([[x + 1, y], [x, y], [x, y + 1]], 0), axis=0) * arc
            jac[0] *= -1
            conv = abs(np.linalg.det(jac)) * (np.pi / 648000)**2 * 1e12
            img = h[1].data.astype(float) * conv
            var = h["VARIANCE"].data.astype(float) * conv**2
            flags = h["FLAGS"].data.astype(np.int64)
            # A handful of unflagged pixels carry near-zero variance. One of
            # them sits beside the target and would otherwise carry a whole
            # wavelength channel on its own.
            ok = ((flags & ~(2**21 + 2**12)) == 0) & np.isfinite(img + var) \
                & (var > 0.25 * np.nanmedian(var))
            yy, xx = np.indices(img.shape); ok &= np.hypot(xx - x, yy - y) < 14
            if ok.sum() < 150:
                return dict(rec, status="masked")
            tab = h["EPSF"].data
            nearest = np.argmin((tab["XCENTER"] - xc)**2 + (tab["YCENTER"] - yc)**2)
            epsf = spline_filter(tab["EPSF"][nearest].astype(float))
            centre = (epsf.shape[0] - 1) / 2

            def render(loc, scale=1.0):
                sx = xx[None] - loc[:, 0, None, None]
                sy = yy[None] - loc[:, 1, None, None]
                psf = map_coordinates(epsf, [centre + sy * 5 / scale,
                                             centre + sx * 5 / scale],
                                      order=3, prefilter=False)
                g, den = np.arange(-9, 10), []
                for a, b in loc:
                    lx, ly = np.round(a) + g - a, np.round(b) + g - b
                    den.append(map_coordinates(
                        epsf, np.broadcast_arrays(centre + ly[:, None] * 5 / scale,
                                                  centre + lx[None] * 5 / scale),
                        order=3, prefilter=False).sum())
                den = np.array(den)
                return (psf / np.where(den > 0, den, 1)[:, None, None]).reshape(len(loc), -1).T

            plane = np.stack([np.ones_like(xx), xx - x, yy - y], axis=2).reshape(-1, 3)
            sig = np.sqrt(var[ok]); b = img[ok] / sig

            def mat(a):
                return np.column_stack((a, plane))[ok.ravel()] / sig[:, None]

            a0 = render(xy)
            frac = (a0[ok.ravel(), :4]**2).sum(0) / np.maximum(1e-9, (a0[:, :4]**2).sum(0))
            if frac[0] < 0.65:
                return dict(rec, status="core", fraction=float(frac[0]))
            use = np.ones(len(S), bool); use[S.kind.values == "catwise"] = False
            a = mat(a0[:, use])

            def shifts(loc):
                return np.hstack([(render(loc + u) - render(loc - u))[ok.ravel()]
                                  / (0.04 * sig[:, None]) for u in np.eye(2) * 0.02])

            coef, err, _ = solve(np.column_stack((a, shifts(xy[1:4]))), b)
            good = (frac[1:] > 0.5) & (coef[1:4] > 10 * err[1:4]) & (err[1:4] > 0)
            shift = np.zeros(2)
            if good.any():
                shift = np.median(coef[-6:].reshape(2, 3)[:, good] / coef[1:4][good], axis=1)
                if np.linalg.norm(shift) > 0.25:
                    shift *= 0
            xy = xy + shift
            variants, res = {}, None
            for vname, scale in (("base", 1.0), ("broad", 1.08)):
                A = mat(render(xy, scale))
                if vname == "base":
                    cols = list(np.where(use)[0]) + [len(S), len(S) + 1, len(S) + 2]
                    keep = np.ones(len(b), bool)
                    for _ in range(3):
                        coef, _, _ = solve(A[keep][:, cols], b[keep])
                        res = b - A[:, cols] @ coef; keep = np.abs(res) < 6
                A, bb = A[keep], b[keep]
                q, _ = np.linalg.qr(A[:, -3:])  # each image keeps its own sky plane
                As = A[:, :-3] - q @ (q.T @ A[:, :-3]); bs = bb - q @ (q.T @ bb)
                variants[vname] = dict(N=As.T @ As, v=As.T @ bs, npix=int(keep.sum()))
            rec.update(status="ok", fraction=float(frac[0]), nref=int(good.sum()),
                       rms=float(np.std(res)), variants=variants)
            return rec

    rows = [extract(os.path.join(CACHE, "spx" if name == "J2352" else f"spx_{name}", u.split("/")[-1])) for u in urls]
    ok = sorted([r for r in rows if r["status"] == "ok"], key=lambda r: r["mjd"])
    season, last = 0, None
    for r in ok:
        if last is not None and r["mjd"] - last > 60:
            season += 1
        r["season"], last = season, r["mjd"]

    def fit(sel, idx, variant="base"):
        n = sum(r["variants"][variant]["N"] for r in sel)
        v = sum(r["variants"][variant]["v"] for r in sel)
        cov = np.linalg.pinv(n[np.ix_(idx, idx)], hermitian=True, rcond=1e-10)
        return cov @ v[idx], cov

    base_idx = np.where(S.kind.values != "catwise")[0]
    noclose = np.where((S.kind.values != "catwise")
                       & ~((S.kind.values == "des") & (S.sep.values < 16)))[0]
    all_idx = np.arange(len(S))
    cat_hits = np.where(S.kind.values == "catwise")[0]; cat = int(cat_hits[0]) if len(cat_hits) else None

    def bb(wl, temp):
        return np.asarray(wl, float)**-3 / np.expm1(14387.77 / (np.asarray(wl, float) * temp))

    # DES i/z/Y and VHS apermag3 J/H/Ks anchor the photosphere. A blackbody is not a
    # DZ atmosphere, so the anchors' own scatter sets the floor the red
    # channels have to beat.
    # J2352 has DES and VHS anchors. The others don't have clean ones, so
    # their photospheres scale from Gaia G and carry that uncertainty.
    if name == "J2352":
        anchors = [(.78, 3631e6 * 10**(-.4 * 18.813)), (.87, 3631e6 * 10**(-.4 * 19.012)),
                   (.99, 3631e6 * 10**(-.4 * 19.072)), (1.25, 1594e6 * 10**(-.4 * 18.5867)),
                   (1.65, 1024e6 * 10**(-.4 * 18.6719)), (2.15, 666.7e6 * 10**(-.4 * 18.4225))]
    else:
        gmag = {"J0954": 19.320, "J0646": 18.873}[name]
        anchors = [(.62, 3631e6 * 10**(-.4 * gmag))]
    norm = np.exp(np.mean([np.log(f / bb(w, t["teff"])) for w, f in anchors]))
    bounds = [1.12, 1.64, 1.90, 2.15, 2.45, 2.85, 3.27, 3.82, 4.42]
    channels = []
    for ch in range(10):
        sel = [r for r in ok if np.searchsorted(bounds, r["wl"]) == ch]
        weights = np.array([r["variants"]["base"]["N"][0, 0] for r in sel])
        wl = float(np.average([r["wl"] for r in sel], weights=weights))
        f, cov = fit(sel, base_idx); err = np.sqrt(np.maximum(0, cov.diagonal()))
        broad, _ = fit(sel, base_idx, "broad")
        alone, _ = fit(sel, noclose)
        with_cat, cov_cat = fit(sel, all_idx)
        seasons = sorted(set(r["season"] for r in sel))
        loo = [fit([r for r in sel if r["season"] != q], base_idx)[0][0]
               for q in seasons if len([r for r in sel if r["season"] != q])]
        jack = float(np.std(loo) * np.sqrt(len(seasons) - 1)) if len(seasons) > 1 else 0.0
        blank = float(np.sqrt(np.mean(f[-8:]**2)))
        anchor_scatter = float(np.std([np.log(f_ / (norm * bb(w_, t["teff"])))
                                           for w_, f_ in anchors])) if len(anchors) > 1 else 0.15
        total = float(np.hypot(np.hypot(max(err[0], blank, jack), abs(broad[0] - f[0])),
                               anchor_scatter * norm * bb(wl, t["teff"])))
        channels.append(dict(
            channel=ch, n_images=len(sel), wl_um=wl, flux_ujy=float(f[0]),
            formal_err=float(err[0]), blank_rms=blank, season_jackknife=jack,
            broad_psf=float(broad[0]), without_close_galaxies=float(alone[0]),
            with_catwise_source=float(with_cat[0]), catwise_flux=float(with_cat[cat]) if cat is not None else None,
            target_catwise_corr=(float(cov_cat[0, cat]
                                       / np.sqrt(cov_cat[0, 0] * cov_cat[cat, cat]))
                                 if cat is not None else None),
            total_err=total, photosphere_ujy=float(norm * bb(wl, t["teff"])),
            excess_ujy=float(f[0] - norm * bb(wl, t["teff"])),
            bright_neighbour_ujy=float(f[1]), blanks=[float(v) for v in f[-8:]]))
    x = pd.DataFrame(channels)
    red = x[x.wl_um > 2.45]
    w = 1 / red.total_err**2
    dust = {}
    grid = np.logspace(-1, 2, 20000); nu = 2.998e14 / grid

    def bolometric(flux35, temp):
        f = flux35 * bb(grid, temp) / bb(3.5, temp)
        return np.trapezoid(f[::-1], nu[::-1])

    star = bolometric(norm * bb(3.5, t["teff"]), t["teff"])
    for temp in (500, 700, 900, 1100, 1400, 1800):
        sel = x[x.wl_um > 2.15]
        a = bb(sel.wl_um.values, temp) / bb(3.5, temp)
        ww = 1 / sel.total_err.values**2
        amp = np.sum(ww * a * sel.excess_ujy) / np.sum(ww * a * a)
        se = np.sqrt(1 / np.sum(ww * a * a))
        dust[str(temp)] = dict(flux_3p5um_ujy=float(amp), err=float(se),
                               l_ratio_95=float(bolometric(max(0.0, amp + 1.645 * se), temp) / star),
                               uninformative=bool(amp + 1.645 * se <= 0))
    return dict(
        n_images=len(rows), status=pd.Series([r["status"] for r in rows]).value_counts().to_dict(),
        seasons=pd.DataFrame(ok).groupby("season").agg(
            n=("wl", "size"), lo=("mjd", "min"), hi=("mjd", "max")).round(2).to_dict("records"),
        scene=S.round(2).to_dict("records"),
        scene_counts=S.kind.value_counts().to_dict(),
        anchors=[dict(wl_um=a, observed_ujy=float(b),
                      model_ujy=float(norm * bb(a, t["teff"]))) for a, b in anchors],
        channels=channels, dust=dust,
        red_excess=dict(mean_ujy=float(np.average(red.excess_ujy, weights=w)),
                        err=float(np.sqrt(1 / w.sum())),
                        chi2_photosphere=float(np.sum((x.excess_ujy / x.total_err)**2)),
                        n_channels=len(x)),
        catwise_bright_neighbour=(dict(w1_ujy=float(309.54e6 * 10**(-.4 * 11.695)),
                                       w2_ujy=float(171.787e6 * 10**(-.4 * 11.761)))
                                  if name == "J2352" else None),
        images=[{k: r.get(k) for k in ("file", "mjd", "det", "status", "wl", "nref", "rms")}
                for r in rows])


def noirlab(name, t):
    """InstCal inventory and detector footprints around one target."""
    inv = query_path(f"noir_{name}", str((t["ra"], t["dec"], 1.3, "instcal")), ".csv")
    hdus = query_path(f"noir_{name}_hdus", str((t["ra"], t["dec"], "2022-01-01", "2026-12-31")), ".csv")
    if os.path.exists(inv) and os.path.exists(hdus):
        return pd.read_csv(inv), pd.read_csv(hdus)
    base = "https://astroarchive.noirlab.edu/api/"
    ra, dec = t["ra"], t["dec"]
    width = 1.3 / np.cos(np.deg2rad(dec))
    ranges = [(ra - width, ra + width)]
    if ra + width > 360:
        ranges = [(ra - width, 360), (0, ra + width - 360)]

    def query(fields, extra, suffix):
        rows = []
        for lo, hi in ranges:
            params = dict(outfields=fields.split(), search=[
                ["instrument", "decam"], ["ra_center", lo, hi],
                ["dec_center", dec - 1.3, dec + 1.3], ["obs_type", "object"],
                ["proc_type", "instcal"]] + extra)
            r = requests.post(base + suffix, json=params, timeout=240)
            r.raise_for_status(); rows += json.loads(r.content)[1:]
        frame = pd.DataFrame(rows)
        # The API sends numbers as strings on a fresh query, while a
        # cached CSV reads them back as floats. Coerce here so a clean
        # replay takes the same path as a cached one.
        for column in frame:
            if any(k in column for k in ("ra_", "dec_", "EXPNUM", "hdu_idx", "exposure")):
                frame[column] = pd.to_numeric(frame[column], errors="coerce")
        return frame

    a = query("archive_filename md5sum ra_center dec_center caldat exposure "
              "ifilter proc_type obs_type prod_type EXPNUM release_date", [],
              "adv_search/find/?limit=20000")
    dra = (a.ra_center - ra + 180) % 360 - 180
    a["dist"] = np.hypot(dra * np.cos(np.deg2rad(dec)), a.dec_center - dec)
    a = a[a.dist < 1.17]
    h = query("archive_filename md5sum EXPNUM caldat ifilter hdu:hdu_idx "
              "hdu:ra_center hdu:dec_center hdu:ra_min hdu:ra_max "
              "hdu:dec_min hdu:dec_max",
              [["prod_type", "image"], ["caldat", "2022-01-01", "2026-12-31"]],
              "adv_search/find/?limit=30000&rectype=hdu")
    a.to_csv(inv, index=False); h.to_csv(hdus, index=False)
    return a, h


def retrieve(digest, path, hdu=None):
    params = dict(hdus=f"0,{hdu}") if hdu else None
    # A single-detector retrieval isn't the archived file, so its bytes
    # can't carry the archive's md5. Full masks can, and do get checked.
    return dict(url=f"https://astroarchive.noirlab.edu/api/retrieve/{digest}/",
                path=path, params=params, minimum=10000,
                digest=None if hdu else digest)


def mask_pixels(path, ra, dec, ccd=None, extension=None):
    with fits.open(path) as h:
        candidates = []
        for i in range(1, len(h)):
            if not h[i].is_image or (extension and i != extension):
                continue
            if ccd is not None and np.isfinite(ccd) and h[i].header.get("CCDNUM") != int(ccd):
                continue
            w = WCS(h[i].header)
            if not w.has_celestial:
                continue
            x, y = w.all_world2pix([[ra, dec]], 0, quiet=True)[0]
            ny, nx = h[i].shape
            if 0 < x < nx and 0 < y < ny:
                candidates.append((i, x, y, nx, ny))
        if not candidates:
            return dict(dq_status="offchip")
        i, x, y, nx, ny = candidates[0]; z = h[i].data
        yy, xx = np.mgrid[int(y - 20):int(y + 21), int(x - 20):int(x + 21)]
        cut = z[int(y - 20):int(y + 21), int(x - 20):int(x + 21)]
        dist = np.hypot(xx - x, yy - y)
        ap, ann, core = dist <= 6, (dist >= 11) & (dist < 17), dist <= 2.5

        def codes(m):
            return ";".join(f"{int(v)}:{int((cut[m] == v).sum())}"
                            for v in np.unique(cut[m]) if v != 0)
        return dict(dq_status="ok", dq_ap_n=int(ap.sum()),
                    dq_ap_flag=int((cut[ap] != 0).sum()), dq_ap_codes=codes(ap),
                    dq_core_flag=int((cut[core] != 0).sum()),
                    dq_ann_flag=int((cut[ann] != 0).sum()), dq_ann_codes=codes(ann),
                    dq_edge_px=float(min(x, nx - 1 - x, y, ny - 1 - y)),
                    dq_plver=h[0].header.get("PLVER"))


def decam():
    """Data-quality masks for every existing frame, plus 2022-2026 coverage."""
    sys.path.insert(0, HERE)
    from decam import calibrated, measure
    de = pd.read_csv(os.path.join(HERE, "decam.csv"), dtype={"source_id": str})
    tg = pd.read_csv(cached("targets_gaia"),
                     dtype={"source_id": str}).set_index("source_id")
    inventory, footprints, mask_jobs, mapping = {}, {}, [], {}
    for name, t in TARGETS.items():
        a, h = noirlab(name, t)
        inventory[name], footprints[name] = a, h
        by_md5 = {r.md5sum: r for r in a.itertuples()}
        masks = {r.archive_filename.split("/")[-1]: r for r in a.itertuples()
                 if r.prod_type == "dqmask"}
        for r in de[de.source_id == t["sid"]].itertuples():
            image = by_md5[r.md5]
            key = image.archive_filename.split("/")[-1].replace("_ooi_", "_ood_")
            mapping[(t["sid"], int(r.expnum))] = masks[key].md5sum
            mask_jobs.append(retrieve(masks[key].md5sum, os.path.join(
                CACHE, "decam_masks", f"{masks[key].md5sum}.fits.fz")))
    fetch_many({j["path"]: j for j in mask_jobs}.values())
    rows = []
    for r in de.itertuples():
        t = tg.loc[r.source_id]
        dt = ((r.mjd if np.isfinite(r.mjd) else 57936.375) - 57936.375) / 365.25
        ra = t.ra + t.pmra * dt / 3600000 / np.cos(np.radians(t.dec))
        dec = t.dec + t.pmdec * dt / 3600000
        digest = mapping[(r.source_id, int(r.expnum))]
        rec = mask_pixels(os.path.join(CACHE, "decam_masks", f"{digest}.fits.fz"),
                          ra, dec, ccd=r.ccd)
        rows.append(dict(source_id=r.source_id, expnum=int(r.expnum),
                         mask_md5=digest, **rec))
    dq = pd.DataFrame(rows)
    de = de.drop(columns=[c for c in dq.columns
                          if c in de.columns and c not in ("source_id", "expnum")])
    de = de.merge(dq, on=["source_id", "expnum"], how="left")
    de.to_csv(os.path.join(HERE, "decam.csv"), index=False)

    # Newer coverage. A pointing within the focal plane's radius isn't
    # coverage, so the detector footprints decide, and the archive numbers
    # science detectors from zero while FITS extensions start at one.
    coverage, new = {}, []
    for name, t in TARGETS.items():
        a, h = inventory[name], footprints[name]
        images = a[a.prod_type == "image"].drop_duplicates("EXPNUM")
        recent = images[images.caldat >= "2022-01-01"]
        inside = h[(h["hdu:ra_min"] <= t["ra"]) & (t["ra"] <= h["hdu:ra_max"])
                   & (h["hdu:dec_min"] <= t["dec"]) & (t["dec"] <= h["hdu:dec_max"])]
        inside = inside[inside.archive_filename.str.contains("_v1.fits")]
        h = h.copy()
        h["margin"] = np.max([(h["hdu:ra_min"] - t["ra"]) * np.cos(np.deg2rad(t["dec"])), (t["ra"] - h["hdu:ra_max"]) * np.cos(np.deg2rad(t["dec"])),
                              h["hdu:dec_min"] - t["dec"], t["dec"] - h["hdu:dec_max"]],
                             axis=0)
        coverage[name] = dict(
            pointings_within_1p17deg=int(len(recent)),
            on_chip_exposures=int(inside.EXPNUM.nunique()),
            filters=recent.ifilter.str.split().str[0].value_counts().to_dict(),
            dates=[str(recent.caldat.min()), str(recent.caldat.max())] if len(recent) else [],
            nearest_footprint_margin_deg=(float(h.groupby("EXPNUM").margin.min().min())
                                          if len(h) else None),
            inventory_dates=[str(images.caldat.min()), str(images.caldat.max())])
        for row in inside.to_dict('records'):
            r = type('R', (), row)()
            mask = a[(a.EXPNUM == r.EXPNUM) & (a.prod_type == "dqmask")
                     & a.archive_filename.str.contains("_v1.fits")]
            new.append(dict(name=name, sid=t["sid"], expnum=int(r.EXPNUM),
                            caldat=r.caldat, ifilter=r.ifilter,
                            hdu=int(row['hdu:hdu_idx']) + 1, image_md5=r.md5sum,
                            image_file=r.archive_filename,
                            mask_md5=mask.md5sum.iloc[0] if len(mask) else None))
    new = pd.DataFrame(new).drop_duplicates(["name", "expnum"])
    jobs = []
    for r in new.itertuples():
        for digest in (r.image_md5, r.mask_md5):
            jobs.append(retrieve(digest, os.path.join(
                CACHE, "decam_hdus", f"{digest}_{r.hdu}.fits"), hdu=r.hdu))
    fetch_many(jobs)
    measured, stars = [], []
    for r in new.itertuples():
        t = TARGETS[r.name]
        field = pd.read_csv(cached(f"{t['sid']}_field"),
                            dtype={"source_id": str})
        path = os.path.join(CACHE, "decam_hdus", f"{r.image_md5}_{r.hdu}.fits")
        d, meta = measure(path, t["sid"], t["ra"], t["dec"], field)
        if d is None:
            measured.append(dict(name=r.name, expnum=r.expnum, caldat=r.caldat,
                                 band=r.ifilter.split()[0], status="offchip"))
            continue
        cal = calibrated(d, t["sid"])
        target = d[d.source_id == t["sid"]].iloc[0]
        with fits.open(path) as h:
            seeing = h[0].header.get("SEEING"); airmass = h[0].header.get("AIRMASS")
        gaia = tg.loc[t["sid"]]; dt = (meta["mjd"] - 57936.375) / 365.25
        mask = mask_pixels(os.path.join(CACHE, "decam_hdus", f"{r.mask_md5}_{r.hdu}.fits"),
                           gaia.ra + gaia.pmra * dt / 3600000 / np.cos(np.radians(gaia.dec)),
                           gaia.dec + gaia.pmdec * dt / 3600000, extension=1)
        if cal["nref"] < 20:
            measured.append(dict(name=r.name, expnum=r.expnum, caldat=r.caldat,
                                 band=r.ifilter.split()[0], status="rejected_nref",
                                 nref=cal["nref"], **meta))
            continue
        measured.append(dict(name=r.name, sid=t["sid"], expnum=r.expnum,
                             caldat=r.caldat, band=r.ifilter.split()[0], hdu=r.hdu,
                             image_md5=r.image_md5, mask_md5=r.mask_md5,
                             seeing=seeing, airmass=airmass, status="ok",
                             target_x=float(target.x), target_y=float(target.y),
                             **meta, **cal, **mask))
        d = d.copy(); d["expnum"], d["caldat"] = r.expnum, r.caldat
        d["mjd"], d["band"], d["name"] = meta["mjd"], r.ifilter.split()[0], r.name
        stars.append(d)
    measured = pd.DataFrame(measured)
    # The VR sequence gets ensemble photometry instead of a colour term.
    # Every star keeps one magnitude and every frame one zero point, which
    # measures the target against its own detector without extrapolating a
    # fit half a magnitude in colour beyond the bluest reference.
    vr = None
    if stars:
        a = pd.concat(stars)
        a = a[(a.name == "J2352") & (a.band == "VR") & (a.flux > 0)].copy()
        counts = a.groupby("source_id").size()
        keep = [s for s in counts[counts >= 25].index
                if a[a.source_id == s].G.iloc[0] < 19.5]
        a = a[a.source_id.isin(keep)].copy(); sid = TARGETS["J2352"]["sid"]
        a["rel"] = 0.0
        star = {s: g.inst.median() for s, g in a.groupby("source_id")}
        for _ in range(60):
            zp = {e: np.median(g.inst - g.source_id.map(star)) for e, g in
                  a[(a.source_id != sid) & (a.rel.abs() < 0.15)].groupby("expnum")}
            star = {s: np.median(g.inst - g.expnum.map(zp))
                    for s, g in a.groupby("source_id")}
            a["rel"] = a.inst - a.expnum.map(zp) - a.source_id.map(star)
        target = a[a.source_id == sid].sort_values("mjd")
        refs = a[(a.G > 15.5) & (a.G < 19.5) & (a.source_id != sid)]
        pivot = refs.groupby(["source_id", "caldat"]).rel.median().unstack()
        nights = {}
        for date, g in target.groupby("caldat"):
            minutes = (g.mjd - g.mjd.iloc[0]) * 1440
            nights[date] = dict(
                n=len(g), median=float(g.rel.median()), std=float(g.rel.std()),
                sem=float(g.rel.std() / np.sqrt(len(g))), span_min=float(minutes.max()),
                slope_mag_hr=float(np.polyfit(minutes, g.rel, 1)[0] * 60),
                first3_minus_last3=float(g.rel.iloc[:3].mean() - g.rel.iloc[-3:].mean()),
                dm_gaia_median=float(measured[(measured.band == "VR")
                                              & (measured.caldat == date)].dm_gaia.median()))
        dates = sorted(nights)
        trends = []
        for (date, source), g in a[(a.G > 15.5) & (a.G < 19.5)].groupby(["caldat", "source_id"]):
            g = g.sort_values("mjd")
            if len(g) >= 8:
                trends.append(dict(caldat=date, source_id=source, G=float(g.G.iloc[0]),
                                   first3_minus_last3=float(g.rel.iloc[:3].mean()
                                                            - g.rel.iloc[-3:].mean())))
        vr = dict(n_stars=len(keep), nights=nights, trends=trends,
                  frames=target[["expnum", "caldat", "mjd", "rel", "x", "y"]]
                  .round(4).to_dict("records"),
                  reference_night_differences={
                      f"{b}_minus_{a_}": dict(
                          n=int(((pivot[b] - pivot[a_]).abs() < 0.1).sum()),
                          median=float((pivot[b] - pivot[a_])[lambda s: s.abs() < 0.1].median()),
                          mad_sd=float(1.4826 * ((pivot[b] - pivot[a_])
                                                 [lambda s: s.abs() < 0.1]).sub(
                              (pivot[b] - pivot[a_])[lambda s: s.abs() < 0.1].median()).abs().median()))
                      for a_, b in [(dates[1], dates[2]), (dates[1], dates[0])]})
    flagged = de[de.dq_ap_flag.fillna(0) > 0]
    return dict(
        masks=dict(n_frames=len(de), status=de.dq_status.value_counts().to_dict(),
                   frames_with_flagged_aperture=int(len(flagged)),
                   flagged=flagged[["source_id", "expnum", "caldat", "band", "ccd",
                                    "qc", "dm", "dq_ap_flag", "dq_ap_codes",
                                    "dq_core_flag", "dq_ann_flag"]].to_dict("records"),
                   fade_frames_clean=int(((de.qc == "pass") & (de.dm > 0.12)
                                          & (de.dq_ap_flag.fillna(0) == 0)).sum()),
                   fade_frames=int(((de.qc == "pass") & (de.dm > 0.12)).sum()),
                   passing_fade_including_j0954_g=int(
                       ((((de.qc == "pass") & (de.dm > 0.12))
                         | ((de.source_id == TARGETS["J0954"]["sid"]) & (de.band == "g")
                            & (de.qc == "pass")))
                        & (de.dq_ap_flag.fillna(0) == 0)).sum()),
                   frames_with_flagged_annulus=int((de.dq_ann_flag.fillna(0) > 0).sum())),
        coverage=coverage, new_frames=measured.round(4).to_dict("records"), vr=vr,
        _vr_stars=a if stars else None)



def chandra():
    """Archival Chandra pointings, calibrated on eROSITA field sources.

    There's no exposure map in the archive distribution, so counts come
    first and a rough flux scale comes from the one usable eRASS1
    calibrator in each pointing, which doesn't establish a same-CCD
    transfer. Without exposure maps or off-axis enclosed-energy
    corrections, Chandra stays qualitative and carries no odds weight.
    """
    jobs = [("J2352", "26925", "5", "acisf26925N002_evt2.fits.gz"),
            ("J0954", "15729", "9", "acisf15729N003_evt2.fits.gz")]
    out = {}
    for name, obs, digit, filename in jobs:
        t = TARGETS[name]
        path = fetch(f"https://heasarc.gsfc.nasa.gov/FTP/chandra/data/byobsid/"
                     f"{digit}/{obs}/primary/{filename}",
                     os.path.join(CACHE, "chandra", filename), minimum=100000)
        # eROSITA sources near the pointing, for the counts-to-flux scale.
        cone = os.path.join(CACHE, f"erass_field_{name}.xml")
        cone = fetch("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync", cone,
              params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable",
                          QUERY="SELECT * FROM erass1main WHERE 1=CONTAINS("
                                f"POINT('ICRS',ra,dec),CIRCLE('ICRS',{t['ra']},"
                                f"{t['dec']},0.4))"))
        field = Table.read(cone, format="votable").to_pandas()
        with fits.open(path) as h:
            e, hd = h["EVENTS"].data, h["EVENTS"].header
            w = WCS(naxis=2)
            w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
            w.wcs.crval = [hd["TCRVL11"], hd["TCRVL12"]]
            w.wcs.crpix = [hd["TCRPX11"], hd["TCRPX12"]]
            w.wcs.cdelt = [hd["TCDLT11"], hd["TCDLT12"]]

            def aperture(ra, dec, lo=200, hi=2300, radius=8):
                x0, y0 = w.all_world2pix([[ra, dec]], 1)[0]
                r = np.hypot(e["x"] - x0, e["y"] - y0) * 0.492
                m = (e["energy"] >= lo) & (e["energy"] < hi)
                annulus = int((m & (r >= 30) & (r < 60)).sum())
                return dict(counts=int((m & (r < radius)).sum()),
                            background=float(annulus * radius**2 / (60**2 - 30**2)),
                            nearest_arcsec=float(r[m].min()) if m.any() else None,
                            off_axis_arcmin=float(np.hypot(x0 - 4096.5, y0 - 4096.5)
                                                  * 0.492 / 60),
                            ccd_ids=sorted(set(int(v) for v in e["ccd_id"][m & (r < radius)])))
            rec = dict(obsid=obs, date=hd["DATE-OBS"], exposure_s=float(hd["EXPOSURE"]),
                       detector=hd["DETNAM"],
                       bands={f"{lo}_{hi}": aperture(t["ra"], t["dec"], lo, hi)
                              for lo, hi in ((200, 2300), (500, 2000), (2000, 7000))},
                       radii={str(r): aperture(t["ra"], t["dec"], radius=r)["counts"]
                              for r in (2, 3, 5, 8, 12, 20)})
            calibrators = []
            for row in field.itertuples():
                a = aperture(row.ra, row.dec)
                a.update(name=row.name, erass_flux=float(row.b1_flux),
                         extent=float(row.source_extent))
                calibrators.append(a)
            good = [c for c in calibrators if c["counts"] - c["background"] > 3
                    and c["extent"] == 0 and c["off_axis_arcmin"] < 10]
            scale = (np.median([c["erass_flux"] / (c["counts"] - c["background"])
                                for c in good]) if good else None)
            soft = rec["bands"]["200_2300"]
            shape, bkg = soft["counts"] + 1, soft["background"]
            counts_ul = float(gammainccinv(shape, 0.0013 * gammaincc(shape, bkg)) - bkg)
            rec.update(calibrators=calibrators, flux_per_count=float(scale) if scale else None,
                       counts_upper_limit=counts_ul,
                       flux_limit=float(counts_ul * scale) if scale else None,
                       luminosity_limit=(float(counts_ul * scale * 4 * np.pi
                                               * (t["dist"] * 3.0856775814913673e18)**2)
                                         if scale else None))
            out[name] = rec
    return out


def archive_inventory():
    """What else covers these fields, including the archives that don't."""
    out = {}
    for name, t in TARGETS.items():
        rec = {}
        for table in ("xmmmstr", "chanmaster", "swiftmastr", "rosmast"):
            path = os.path.join(CACHE, f"heasarc_{table}_{name}.xml")
            path = fetch("https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync", path,
                  params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable",
                              QUERY=f"SELECT * FROM {table} WHERE 1=CONTAINS("
                                    f"POINT('ICRS',ra,dec),CIRCLE('ICRS',{t['ra']},"
                                    f"{t['dec']},0.5))"), minimum=200)
            try:
                table_data = Table.read(path, format="votable")
            except Exception as error:
                rec[table] = dict(n=None, error=repr(error)[:160]); continue
            if len(table_data):
                sep = SkyCoord(t["ra"], t["dec"], unit="deg").separation(
                    SkyCoord(np.array(table_data["ra"]), np.array(table_data["dec"]),
                             unit="deg")).arcmin
                rec[table] = dict(n=len(table_data), nearest_arcmin=float(np.min(sep)))
            else:
                rec[table] = dict(n=0)
        q = ("SELECT * FROM ivoa.ObsCore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),"
                 f"CIRCLE('ICRS',{t['ra']},{t['dec']},0.1))")
        eso = post_csv("https://archive.eso.org/tap_obs/sync",
                       dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
                       os.path.join(CACHE, f"eso_{name}.csv"))
        x = pd.read_csv(eso)
        if len(x):
            x["sep_arcsec"] = np.hypot((x.s_ra - t["ra"]) * 3600
                                       * np.cos(np.deg2rad(t["dec"])),
                                       (x.s_dec - t["dec"]) * 3600)
            rec["eso"] = dict(n=len(x), nearest_arcsec=float(x.sep_arcsec.min()),
                              instruments=x.instrument_name.value_counts().to_dict())
        else:
            rec["eso"] = dict(n=0)
        out[name] = rec
    out["notes"] = dict(
        splus="no coverage found at the three positions when checked",
        atlas="forced photometry needs a registered account, so it wasn't used",
        rubin_dp1="the seven commissioning fields weren't these fields",
        tess="21 arcsecond pixels with brighter neighbours inside them",
        legacy_surveys="largely the same DECam exposures already measured directly",
        status="manual archive checks, not query output")
    return out


def asassn():
    """ASAS-SN V3, tested on the known fade before it's trusted with anything.

    Only J2352-5459 has a V3 light curve. Its 21-arcsecond neighbour is
    sixty times brighter and the two fields disagree on the baseline, so
    the useful question isn't what the curve shows. It's whether it
    recovers a fade we know happened.
    """
    try:
        from asassnV3 import Client
    except ImportError:
        return dict(status="asassnV3 not installed")
    client, out = Client(), {}
    for label, star in (("J2352", 154840880), ("neighbor", 154840879)):
        for product in ("reduced", "subtracted_ref"):
            path = os.path.join(CACHE, f"asassn_{label}_{star}_{product}.csv")
            if not os.path.exists(path):
                client.star_lc(star, product=product, cols="full").to_pandas().to_csv(
                    path, index=False)
    d = pd.read_csv(os.path.join(CACHE, "asassn_J2352_154840880_subtracted_ref.csv"))
    d["mjd"] = d.bjd - 2400000.5
    clean = d[d.quality == 0]
    epochs = {"deep_2018": (58200, 58400), "fade_2019": (58550, 58650),
              "quiet_2019": (58800, 58900), "vr_2022": (59550, 59650),
              "recent": (60800, 61400)}
    fields = {}
    for (field, band), g in clean.groupby(["field", "band"]):
        rec = dict(n=len(g), baseline_mjy=float(g.flux.median()), epochs={})
        for label, (lo, hi) in epochs.items():
            q = g[g.mjd.between(lo, hi)]
            if len(q):
                w = 1 / q.flux_err**2
                rec["epochs"][label] = dict(n=len(q),
                                            flux=float(np.average(q.flux, weights=w)),
                                            formal_err=float(np.sqrt(1 / w.sum())),
                                            median=float(q.flux.median()))
        g = g.copy(); g["night"] = g.mjd.round()
        nights = []
        for night, h in g.groupby("night"):
            if len(h) >= 3:
                w = 1 / h.flux_err**2
                nights.append((night, len(h), np.average(h.flux, weights=w),
                               np.sqrt(1 / w.sum())))
        x = pd.DataFrame(nights, columns=["mjd", "n", "flux", "err"])
        rec.update(n_nights=len(x), night_sd=float(x.flux.std()),
                   brightest_nights=x.nlargest(5, "flux").round(3).to_dict("records"))
        fields[f"{field}_{band}"] = rec
    # Bright nights only count as outburst candidates if both fields see
    # them. The 1.4 mJy nights don't survive that test.
    nightly = {}
    for (field, band), g in clean[clean.band == "g"].groupby(["field", "band"]):
        g = g.copy(); g["night"] = g.mjd.round()
        nightly[field] = g.groupby("night").flux.median()
    both = pd.concat(nightly, axis=1).dropna()
    brightest = both.assign(minimum=both.min(axis=1)).nlargest(5, "minimum")
    out = dict(n_epochs=len(d), n_clean=len(clean), fields=fields,
               cross_field_brightest=brightest.reset_index().round(3).to_dict("records"),
               other_stars="J0954 and J0646 aren't matched in V3",
               expected_target_mjy=0.15)
    return out


def mosaic():
    """Mosaic-2 InstCal frames from 2006-2010, calibrated against DES.

    The old zenithal-polynomial WCS doesn't survive modern wcslib, so the
    code reads each detector as a tangent plane and then fits the leftover
    distortion from bright-star peaks. Frames whose astrometry or reference
    scatter won't settle get recorded and dropped, not quietly averaged in.
    """
    sys.path.insert(0, HERE)
    from decam import aperture
    t, sid = TARGETS["J2352"], TARGETS["J2352"]["sid"]
    inventory = query_path("mosaic_J2352", str((t["ra"], t["dec"], "mosaic_2", .7, .5)), ".csv")
    if not os.path.exists(inventory):
        params = dict(outfields=("archive_filename md5sum ra_center dec_center caldat "
                                 "exposure ifilter proc_type obs_type prod_type").split(),
                      search=[["instrument", "mosaic_2"],
                              ["ra_center", t["ra"] - .7, t["ra"] + .7],
                              ["dec_center", t["dec"] - .5, t["dec"] + .5],
                              ["obs_type", "object"], ["proc_type", "instcal"]])
        r = requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?limit=5000",
                          json=params, timeout=240); r.raise_for_status()
        a = pd.DataFrame(json.loads(r.content)[1:])
        for column in ("ra_center", "dec_center", "exposure"):
            a[column] = pd.to_numeric(a[column], errors="coerce")
        dra = (a.ra_center - t["ra"] + 180) % 360 - 180
        a["dist"] = np.hypot(dra * np.cos(np.deg2rad(t["dec"])), a.dec_center - t["dec"])
        a[a.dist < 0.4].to_csv(inventory, index=False)
    des_sql = ("select coadd_object_id,ra,dec,mag_auto_g,mag_auto_r,mag_auto_i,"
                   "mag_auto_z,mag_auto_y,extended_class_coadd from des_dr2.main where "
                   "ra between 357.80 and 358.25 and dec between -55.15 and -54.82")
    des_path = query_path("des_wide", des_sql, ".csv")
    des_query(des_sql, des_path)
    a = pd.read_csv(inventory)
    fetch_many([retrieve(r.md5sum, os.path.join(CACHE, "mosaic", r.md5sum + ".fits"))
                for r in a.itertuples()])
    field = pd.read_csv(cached(f"{sid}_field"), dtype={"source_id": str})
    des = pd.read_csv(des_path)
    arc = np.array([3600 * np.cos(np.deg2rad(-55)), 3600])
    dd = cdist(field[["ra", "dec"]].values * arc, des[["ra", "dec"]].values * arc)
    field["desidx"], field["des_dist"] = dd.argmin(1), dd.min(1)
    for band in "griz":
        field["des_" + band] = np.where(
            field.des_dist < 1.2, des["mag_auto_" + band].values[field.desidx.astype(int)], np.nan)

    def tangent(hd):
        hd = hd.copy(); hd["CTYPE1"] = "RA---TAN"; hd["CTYPE2"] = "DEC--TAN"
        for k in list(hd):
            if k.startswith("PV"):
                del hd[k]
        return WCS(hd)

    rows = []
    for r in a[a.prod_type == "image"].sort_values("caldat").itertuples():
        rec = dict(caldat=r.caldat, band=r.ifilter.split()[0], md5=r.md5sum,
                   status="failed")
        try:
            with fits.open(os.path.join(CACHE, "mosaic", r.md5sum + ".fits")) as h:
                found = None
                for i in range(1, len(h)):
                    w = tangent(h[i].header)
                    x, y = w.all_world2pix([[t["ra"], t["dec"]]], 0, quiet=True)[0]
                    ny, nx = h[i].shape
                    if 40 < x < nx - 40 and 40 < y < ny - 40:
                        found = (i, w); break
                if not found:
                    rec["status"] = "offchip"; rows.append(rec); continue
                i, w = found; img = h[i].data.astype(float); mjd = h[0].header["MJD-OBS"]
                f = field.copy(); dt = (mjd - 57936.375) / 365.25
                f["ra_t"] = f.ra + f.pmra.fillna(0) * dt / 3600000 / np.cos(np.radians(f.dec))
                f["dec_t"] = f.dec + f.pmdec.fillna(0) * dt / 3600000
                f[["x", "y"]] = w.all_world2pix(f[["ra_t", "dec_t"]].values, 0, quiet=True)
                ny, nx = img.shape
                f = f[(f.x > 40) & (f.x < nx - 40) & (f.y > 40) & (f.y < ny - 40)].copy()
                pts = []
                for s in f[f.phot_g_mean_mag < 16].itertuples():
                    z = img[int(s.y - 15):int(s.y + 16), int(s.x - 15):int(s.x + 16)]
                    j = np.unravel_index(np.argmax(z), z.shape)
                    if z.max() - np.median(img) > 20:
                        pts.append((s.x, s.y, int(s.x - 15) + j[1] - s.x,
                                    int(s.y - 15) + j[0] - s.y))
                pts = np.array(pts)

                def design(x, y):
                    return np.column_stack([np.ones(len(x)), x / 1000, y / 1000,
                                            (x / 1000)**2, (y / 1000)**2, x * y / 1e6])
                keep = np.ones(len(pts), bool)
                for _ in range(4):
                    A = design(pts[keep, 0], pts[keep, 1])
                    cx = np.linalg.lstsq(A, pts[keep, 2], rcond=None)[0]
                    cy = np.linalg.lstsq(A, pts[keep, 3], rcond=None)[0]
                    pred = np.column_stack([design(pts[:, 0], pts[:, 1]) @ cx,
                                            design(pts[:, 0], pts[:, 1]) @ cy])
                    keep = np.hypot(pts[:, 2] - pred[:, 0], pts[:, 3] - pred[:, 1]) < 3
                A = design(f.x.values, f.y.values); f["x"] += A @ cx; f["y"] += A @ cy
                out = []
                for s in f.itertuples():
                    z = aperture(img, s.x, s.y, r=8, r1=14, r2=22)
                    if z and z[0] > 0:
                        out.append((s.source_id, s.phot_g_mean_mag, s.x, s.y,
                                    s.des_g, s.des_r, s.des_i, s.des_z, *z))
                d = pd.DataFrame(out, columns=["source_id", "G", "x", "y", "des_g",
                                               "des_r", "des_i", "des_z", "flux", "err",
                                               "sky", "rms", "peak"])
                d["inst"] = -2.5 * np.log10(d.flux)
                band = rec["band"]; d["des"] = d["des_" + band]
                d["gr"] = d.des_g - d.des_r
                ref = d[(d.G > 15) & (d.G < 19.5) & (d.flux > 8 * d.err)
                        & d.des.notna() & d.gr.notna() & (d.source_id != sid)].copy()
                ref["off"] = ref.inst - ref.des
                for _ in range(4):
                    if len(ref) < 8:
                        break
                    c = np.polyfit(ref.gr, ref.off, 1)
                    ref["res"] = ref.off - np.polyval(c, ref.gr)
                    ref = ref[abs(ref.res) < 0.2]
                target = d[d.source_id == sid]
                rec.update(mjd=float(mjd), astrometric_stars=int(keep.sum()),
                           nref=len(ref))
                if len(target) and len(ref) >= 8:
                    target = target.iloc[0]
                    rec.update(status="ok", ref_scatter=float(ref.res.std()),
                               target_snr=float(target.flux / target.err),
                               dm_des=float(target.inst - np.polyval(c, target.gr)
                                            - target.des))
        except Exception as error:
            rec["error"] = repr(error)[:160]
        rows.append(rec)
    good = [r for r in rows if r["status"] == "ok" and r.get("ref_scatter", 9) < 0.07
            and r["nref"] >= 15]
    return dict(frames=rows, usable=good)


def xp_spectra(vr_frames):
    """Gaia XP synthetic VR photometry, H-alpha limits, and astrometry.

    Synthetic photometry removes the colour extrapolation that made the
    VR zero point untrustworthy, because the target and every reference
    get measured through the same published filter curve. It doesn't
    remove XP's own systematics for an unusual spectrum, so the absolute
    depth stays likely rather than measured.
    """
    try:
        from gaiaxpy import calibrate
    except ImportError:
        return dict(status="gaiaxpy not installed")
    star_ids = sorted(set(vr_frames["source_id"])) if vr_frames is not None else []
    ids = sorted(set(star_ids + [t["sid"] for t in TARGETS.values()]))
    frames = []
    for sid in ids:
        path = os.path.join(CACHE, "xp", f"{sid}.csv")
        try:
            path = fetch("https://gea.esac.esa.int/data-server/data", path,
                  params=dict(RETRIEVAL_TYPE="MEAN_SPECTRUM_XP", ID=sid,
                              RELEASE="Gaia DR4", DATA_STRUCTURE="DATAMODEL_GAIA",
                              FORMAT="csv"), minimum=500, attempts=2)
            x = pd.read_csv(path)
            if len(x):
                frames.append(x)
        except Exception:
            pass
    spec, wl = calibrate(pd.concat(frames), save_file=False, release="dr4")
    curve = fetch("https://svo2.cab.inta-csic.es/theory/fps/fps.php",
                  os.path.join(CACHE, "decam_vr_filter.xml"),
                  params=dict(ID="CTIO/DECam.VR_filter"))
    table = Table.read(curve, format="votable")
    trans = np.interp(wl, np.array(table["Wavelength"]) / 10,
                      np.array(table["Transmission"]), left=0, right=0)
    synthetic = {}
    for row in spec.itertuples():
        flux = np.array(row.flux)
        synthetic[str(row.source_id)] = float(
            -2.5 * np.log10(np.trapezoid(flux * trans * wl, wl)))
    out = dict(n_spectra=len(spec), stars={})
    if vr_frames is not None:
        q = vr_frames.copy(); q["syn"] = q.source_id.map(synthetic)
        sid = TARGETS["J2352"]["sid"]; nights = []
        for expnum, g in q.groupby("expnum"):
            refs = g[(g.source_id != sid) & g.syn.notna()
                     & (g.G > 15.5) & (g.G < 19.5)].copy()
            refs["off"] = refs.inst - refs.syn
            for _ in range(4):
                refs = refs[abs(refs.off - refs.off.median()) < 0.2]
            target = g[g.source_id == sid].iloc[0]
            nights.append(dict(expnum=int(expnum), caldat=g.caldat.iloc[0],
                               mjd=float(target.mjd), nref=len(refs),
                               ref_scatter=float(refs.off.std()),
                               dm_xp_mean=float(target.inst - target.syn
                                                - refs.off.median())))
        x = pd.DataFrame(nights)
        # Gaia's mean spectrum includes the fade, so it sits 0.026 mag
        # below baseline in G. The correction is small and explicit.
        x["dm_baseline"] = x.dm_xp_mean + 0.026
        out["vr"] = dict(frames=x.round(4).to_dict("records"),
                         nights=x.groupby("caldat").agg(
                             n=("expnum", "size"), dm=("dm_baseline", "median"),
                             std=("dm_baseline", "std")).round(3).to_dict("index"))
    for name, t in TARGETS.items():
        rows = spec[spec.source_id.astype(str) == t["sid"]]
        if not len(rows):
            continue
        flux, err = np.array(rows.iloc[0].flux), np.array(rows.iloc[0].flux_error)

        def band(lo, hi):
            m = (wl >= lo) & (wl < hi)
            return float(np.median(flux[m])), float(np.median(err[m]))
        blue, line, red = band(635, 650), band(650, 665), band(665, 680)
        continuum = (blue[0] + red[0]) / 2
        out["stars"][name] = dict(
            halpha_excess_fraction=float(line[0] / continuum - 1),
            halpha_band_err_fraction=float(line[1] / continuum),
            ca_hk_ratio=float(band(390, 400)[0] / band(400, 420)[0]),
            spectrum=[dict(wl_nm=int(w), flux=float(flux[wl == w][0]),
                           err=float(err[wl == w][0])) for w in range(360, 1020, 20)])
    full = gaia_tap("SELECT * FROM gaiadr4.gaia_source WHERE source_id IN (%s)"
                    % ",".join(t["sid"] for t in TARGETS.values()), "gaia_source_full.csv")
    s = pd.read_csv(full, dtype={"source_id": str}).set_index("source_id")
    for name, t in TARGETS.items():
        r = s.loc[t["sid"]]
        out.setdefault("astrometry", {})[name] = {
            k: (float(r[k]) if pd.notna(r[k]) else None) for k in
            ("parallax", "parallax_error", "pmra", "pmdec", "ruwe",
             "astrometric_excess_noise", "ipd_frac_multi_peak",
             "ipd_gof_harmonic_amplitude")}
    for table_name in ("nss_acceleration_astro", "nss_two_body_orbit",
                       "vari_eclipsing_binary", "vari_compact_companion"):
        try:
            path = gaia_tap(f"SELECT * FROM gaiadr4.{table_name} WHERE source_id IN (%s)"
                            % ",".join(t["sid"] for t in TARGETS.values()),
                            f"gaia_{table_name}.csv")
            out[table_name] = int(len(pd.read_csv(path)))
        except Exception as error:
            out[table_name] = repr(error)[:120]
    return out


def physical():
    """What the fade shapes themselves allow, without another archive."""
    lc = pd.read_csv(os.path.join(HERE, "lightcurves.csv"), dtype={"source_id": str})
    out = {}
    for name, t in TARGETS.items():
        g = lc[(lc.source_id == t["sid"]) & (lc.survey == "GaiaG")].sort_values("mjd")
        ev = EVENTS[name]
        fade, quiet = g[g.mjd.between(*ev)], g[~g.mjd.between(*ev)]
        radius = t["radius"] * 6.378e8
        luminosity = 4 * np.pi * radius**2 * 5.6704e-5 * t["teff"]**4
        # A clump crossing in the 2022 VR sequence, or an edge Gaia would
        # have seen, sets the scale: orbital speeds inside the Roche limit
        # cross these stars in about a minute.
        speeds = {}
        for hours in (4, 12, 24, 100):
            a = (6.674e-8 * t["mass"] * 1.9885e33 * (hours * 3600)**2
                 / (4 * np.pi**2))**(1 / 3)
            speeds[str(hours)] = dict(a_rstar=float(a / radius),
                                      speed_km_s=float(2 * np.pi * a / (hours * 3600) / 1e5),
                                      crossing_s=float(2 * radius
                                                       / (2 * np.pi * a / (hours * 3600))))
        # J0954's 0.70 mag visit has signal-to-noise of only 21, so its
        # physical scale comes from the median fade visit instead. The
        # deepest visit stays recorded, labelled for what it is.
        typical = float(fade[fade.dm > 0.08].dm.median()) if name == "J0954" else float(fade.dm.max())
        depth = float(1 - 10**(-.4 * typical))
        out[name] = dict(
            luminosity_erg_s=float(luminosity), deepest_gaia_dm=float(fade.dm.max()),
            deepest_visit_note=("one weak visit, signal-to-noise 21 and flat BP; "
                                "blocked fraction and dust mass use the median fade"
                                if name == "J0954" else None),
            physical_scale_dm=typical, blocked_fraction=depth,
            fade_visits=int((fade.dm > 0.08).sum()), event_visits=len(fade),
            duty_cycle_gaia=float((fade.dm > 0.08).mean()),
            baseline_sd=float(quiet.dm.std()), baseline_max=float(quiet.dm.max()),
            # Optically thick dust over the blocked area, grains of a
            # micron: an order of magnitude, not a measurement.
            dust_mass_g=float(depth * np.pi * radius**2 * 1e-4 * 3),
            orbits=speeds)
    return out

def odds(xray, chandra_data=None):
    """The journal's odds model with only the quantified checks folded in.

    The 2022 VR variability doesn't enter: clumpy debris can brighten in
    minutes, but so can cataclysmic-variable flickering, and counting it
    for either side would be choosing the answer.
    """
    priors = dict(debris=4.4e-4, cv=1e-3, blend=5e-4, artefact=1e-3, eclipse=1e-4)
    factors = {
        "J2352": dict(cv=xray["targets"]["J2352"]["cv_likelihood"]["factor"],
                      blend=0.5, artefact=0.5),
        "J0954": dict(cv=xray["targets"]["J0954"]["cv_likelihood"]["factor"],
                      blend=1.0, artefact=0.7),
        "J0646": dict(cv=xray["targets"]["J0646"]["cv_likelihood"]["factor"],
                      blend=1.0, artefact=0.7)}
    joint_sensitivity = {}
    if chandra_data:
        # Chandra stays out of the weighting: one faint calibrator on a
        # different CCD can't carry an exposure map, off-axis enclosed
        # energy, and contamination. This records what a correctly joint
        # integration would have given, so nobody has to guess.
        for name, rec in chandra_data.items():
            if not rec.get("flux_per_count"):
                continue
            e = xray["targets"][name]["bands"]["soft_0.2_2.3keV"]
            c = rec["bands"]["200_2300"]
            area = 4 * np.pi * (TARGETS[name]["dist"] * 3.0856775814913673e18)**2
            observations = [(e["counts"], e["background"],
                             e["counts_upper_limit"] / e["luminosity_limit"] * 1e30),
                            (c["counts"], c["background"],
                             1e30 / (rec["flux_per_count"] * area))]
            joint_sensitivity[name] = dict(
                joint_factor=cv_factor(observations),
                joint_factor_low_tail_1e27=cv_factor(observations, low=1e27),
                used_in_odds=False)
    likes = {"J2352": dict(debris=.5, cv=.04, blend=.005, artefact=.001, eclipse=.001),
             "J0954": dict(debris=.4, cv=.10, blend=.02, artefact=.002, eclipse=.001),
             "J0646": dict(debris=.3, cv=.15, blend=.10, artefact=.002, eclipse=.001)}
    out = {}
    for name, like in likes.items():
        like = {k: v * factors[name].get(k, 1.0) for k, v in like.items()}
        out[name] = dict(likelihoods=like, factors=factors[name])
        for label, prior in (("nominal", priors),
                             ("skeptical", {k: v / 2 if k == "debris" else v * 3
                                            for k, v in priors.items()})):
            weight = {k: prior[k] * like[k] for k in prior}
            out[name][label] = {k: float(v / sum(weight.values()))
                                for k, v in weight.items()}
    return dict(priors=priors, targets=out, joint_chandra_sensitivity=joint_sensitivity,
                status="subjective sensitivity table, not headline probabilities")


if __name__ == "__main__":
    download_fields()
    result = dict(cache=CACHE)
    result["gaia_ccd"] = {n: gaia_ccd(n) for n in TARGETS}
    print("gaia ccd done", flush=True)
    result["erass"] = erass(); print("erass done", flush=True)
    result["chandra"] = chandra(); print("chandra done", flush=True)
    result["spherex"] = {n: spherex(n) for n in TARGETS}
    print("spherex done", flush=True)
    result["decam"] = decam(); print("decam done", flush=True)
    vr_stars = result["decam"].pop("_vr_stars", None)
    result["asassn"] = asassn(); print("asassn done", flush=True)
    result["mosaic"] = mosaic(); print("mosaic done", flush=True)
    result["xp"] = xp_spectra(vr_stars); print("xp done", flush=True)
    result["archives"] = archive_inventory()
    result["physical"] = physical()
    result["odds"] = odds(result["erass"], result["chandra"])
    result.pop("cache")
    with open(os.path.join(HERE, "followup.json"), "w") as f:
        json.dump(clean(result), f, indent=1)
    print(json.dumps(clean(result["odds"]), indent=1))
