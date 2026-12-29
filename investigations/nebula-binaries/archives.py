"""Archives, the frozen sample, catalogue queries and epoch reduction."""



import gzip
import hashlib
import io
import time
import zipfile
from pathlib import Path
from urllib.parse import urljoin

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
C = HERE.parents[1] / "data/cache/nebula-binaries"
ESA = "https://gea.esac.esa.int/"
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _key(tag, text):
    return C / f"{tag}-{hashlib.sha256(text.encode()).hexdigest()[:16]}"


def _session():
    s = requests.Session()
    s.headers["User-Agent"] = "astronomy-research nebula-binaries (github.com/EricHe98/astronomy-research)"
    return s


def tap(query, tag="tap"):
    """Gaia TAP (async). Returns a DataFrame with identifier columns as text."""
    C.mkdir(parents=True, exist_ok=True)
    path = _key(tag, query).with_suffix(".csv")
    if not path.exists():
        s = _session()
        for attempt in range(4):
            try:
                r = s.post(
                    ESA + "tap-server/tap/async",
                    data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
                              QUERY=query, PHASE="RUN", MAXREC=1000000),
                    allow_redirects=False, timeout=60,
                )
                r.raise_for_status()
                job = urljoin(ESA, r.headers["Location"])
                for _ in range(300):
                    time.sleep(2)
                    phase = s.get(job + "/phase", timeout=60).text.strip()
                    if phase == "COMPLETED":
                        break
                    if phase == "PENDING":
                        s.post(job + "/phase", data={"PHASE": "RUN"}, timeout=40)
                    if phase in ("ERROR", "ABORTED"):
                        raise ValueError(s.get(job + "/error", timeout=50).text[-1200:])
                else:
                    raise TimeoutError(job)
                r = s.get(job + "/results/result", timeout=300)
                r.raise_for_status()
                break
            except (requests.RequestException, TimeoutError, ValueError):
                if attempt == 3:
                    raise
                time.sleep(5 * (attempt + 1))
        if r.content.lstrip().startswith(b"<"):
            raise ValueError(r.text[:500])
        path.write_bytes(r.content)
    dtypes = {c: str for c in ("source_id", "dr3_source_id", "source_id_secondary",
                                "solution_id", "transit_id")}
    head = pd.read_csv(path, nrows=0).columns
    return pd.read_csv(path, dtype={k: v for k, v in dtypes.items() if k in head},
                       low_memory=False)


def vizier(source, extra=None):
    """Full VizieR table as TSV from the Harvard mirror, comments stripped."""
    C.mkdir(parents=True, exist_ok=True)
    params = {"-source": source, "-out.all": "", "-out.max": 100000}
    params.update(extra or {})
    path = _key("viz", repr(sorted(params.items()))).with_suffix(".tsv")
    if not path.exists():
        s = _session()
        for attempt in range(10):
            try:
                r = s.get(VIZIER, params=params, timeout=180)
                r.raise_for_status()
                if b"#Table" in r.content or b"#RESOURCE" in r.content:
                    break
                raise ValueError(r.text[:300])
            except (requests.RequestException, ValueError):
                if attempt == 9:
                    raise
                time.sleep(5 * (attempt + 1))
        path.write_bytes(r.content)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    body = [z for z in lines if not z.startswith("#") and z.strip()]
    # Under the header VizieR puts a units row, then a dashed separator.
    assert set(body[2]) <= set("- \t"), body[2][:120]
    kept = [body[0]] + body[3:]
    return pd.read_csv(io.StringIO("\n".join(kept)), sep="\t", dtype=str)


def fetch(url, tag, params=None, check=None):
    """Cached GET returning bytes; `check` must appear in the payload."""
    C.mkdir(parents=True, exist_ok=True)
    path = _key(tag, url + repr(sorted((params or {}).items())))
    if not path.exists():
        s = _session()
        last = None
        for attempt in range(10):
            try:
                r = s.get(url, params=params, timeout=180)
                r.raise_for_status()
                if check and check not in r.content:
                    raise ValueError(f"missing {check!r}: {r.content[:200]!r}")
                path.write_bytes(r.content)
                break
            except Exception as e:  # noqa: BLE001 - retry, then surface
                last = e
                if attempt == 9:
                    raise
                time.sleep(5 * (attempt + 1))
        assert path.exists(), last
    return path.read_bytes()


def epochs(kind, ids):
    """Gaia DR4 DataLink epoch product for a batch of source identifiers.

    Missing sources simply don't appear; callers record coverage themselves.
    """
    C.mkdir(parents=True, exist_ok=True)
    ids = [str(i) for i in ids]
    path = _key(kind.lower(), ",".join(ids)).with_suffix(".csv.gz")
    if not path.exists():
        s = _session()
        params = dict(RETRIEVAL_TYPE=kind, ID=",".join(ids), RELEASE="Gaia DR4",
                      FORMAT="csv", DATA_STRUCTURE="DATAMODEL_GAIA", VALID_DATA="false")
        for attempt in range(10):
            try:
                r = s.get(ESA + "data-server/data", params=params, timeout=(20, 300))
                r.raise_for_status()
                b = r.content
                if b.lstrip().startswith(b"<"):
                    raise ValueError(b[:200])
                break  # an empty body means no source in the batch has it
            except Exception:
                if attempt == 9:
                    raise
                time.sleep(3 * (attempt + 1))
        if b.startswith(b"PK"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                blobs = [z.read(p) for p in z.namelist()
                         if p.endswith((".csv", ".csv.gz"))]
        else:
            blobs = [b]
        parts = []
        for buf in blobs:
            if buf[:2] == b"\x1f\x8b":
                buf = gzip.decompress(buf)
            if b"source_id" not in buf[:1000]:
                continue  # e.g. a readme inside the zip
            parts.append(pd.read_csv(io.BytesIO(buf), dtype=str, low_memory=False))
        a = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({"source_id": []})
        assert set(a.source_id) <= set(ids)
        a.to_csv(path, index=False, compression={"method": "gzip", "mtime": 0})
    return pd.read_csv(path, dtype=str, low_memory=False)


def epoch_batches(kind, ids, size=25, workers=4):
    from concurrent.futures import ThreadPoolExecutor

    ids = sorted(str(i) for i in ids)
    groups = [ids[i:i + size] for i in range(0, len(ids), size)]
    with ThreadPoolExecutor(workers) as pool:
        parts = list(pool.map(lambda g: epochs(kind, g), groups))
    parts = [p for p in parts if len(p)]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({"source_id": []})


def cones(rows, radius_arcsec, ra="ra", dec="dec"):
    return " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r[ra]},{r[dec]},{radius_arcsec/3600:.10f}))"
        for _, r in rows.iterrows()
    )



# --- sample ---
import numpy as np
import pandas as pd



def num(d, cols):
    for c in cols:
        d[c] = pd.to_numeric(d[c].astype(str).str.strip(), errors="coerce")
    return d


def chornay():
    d = vizier("J/A+A/656/A110/tablea1")
    d = num(d, ["RA_ICRS", "DE_ICRS", "Rel", "Sep", "pnRad", "rcomb"])
    d = d[d.Rel >= 0.5].copy()
    d["edr3"] = d.GaiaEDR3.str.strip()
    d["name_cw"] = d.Name.str.strip()
    d["png_cw"] = "PN G" + d.PNG.str.strip()
    return d[["edr3", "name_cw", "png_cw", "RA_ICRS", "DE_ICRS", "Rel", "Sep",
              "pnRad", "pnStat", "rcomb"]].rename(
        columns=dict(RA_ICRS="ra_cw", DE_ICRS="dec_cw", Rel="rel", Sep="sep_cw",
                     pnRad="pn_rad_arcsec", pnStat="pn_stat", rcomb="dist_cw_pc"))


def gonzalez():
    d = vizier("J/A+A/656/A51/tablea1")
    d["Group"] = d["Group"].str.strip()
    d = num(d, ["RA_ICRS", "DE_ICRS", "Dang", "AV", "(BP-RP)0"])
    d = d[d.Group.isin(["A", "B"])].copy()
    d["edr3"] = d.GaiaEDR3.str.strip()
    d["name_gs"] = d.OName.str.strip()
    d["png_gs"] = d.PNG.str.strip()
    return d[["edr3", "name_gs", "png_gs", "Group", "RA_ICRS", "DE_ICRS", "Dang",
              "AV", "(BP-RP)0"]].rename(
        columns=dict(Group="group_gs", RA_ICRS="ra_gs", DE_ICRS="dec_gs",
                     Dang="sep_gs", AV="av_gs", **{"(BP-RP)0": "bprp0_gs"}))


def build():
    cw, gs = chornay(), gonzalez()
    assert cw.edr3.is_unique and gs.edr3.is_unique
    d = cw.merge(gs, on="edr3", how="outer", validate="1:1")
    d["in_cw"] = d.rel.notna()
    d["in_gs"] = d.group_gs.notna()
    d["name"] = d.name_cw.where(d.name_cw.notna() & (d.name_cw != ""), d.name_gs)
    d["png"] = d.png_cw.where(d.png_cw.notna(), d.png_gs)
    d["ra_cat"] = d.ra_cw.where(d.ra_cw.notna(), d.ra_gs)
    d["dec_cat"] = d.dec_cw.where(d.dec_cw.notna(), d.dec_gs)
    # One nebula under two identifiers: keep both, flag the dispute.
    counts = d.png.map(d.png.value_counts())
    d["disputed_counterpart"] = counts > 1

    ids = ",".join(sorted(d.edr3))
    ng = tap(
        "SELECT dr3_source_id, source_id, angular_distance, probable_match "
        f"FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids})",
        "dr3neighbourhood",
    )
    probable = ng[ng.probable_match.astype(str).isin(["true", "True", "1"])]
    n_prob = probable.groupby("dr3_source_id").size()
    unique = probable[probable.dr3_source_id.map(n_prob) == 1]
    d = d.merge(
        unique.rename(columns=dict(dr3_source_id="edr3", source_id="source_id",
                                   angular_distance="match_sep_mas"))
        [["edr3", "source_id", "match_sep_mas"]],
        on="edr3", how="left", validate="1:1",
    )
    d["n_probable"] = d.edr3.map(n_prob).fillna(0).astype("Int64")
    d["n_neighbours"] = d.edr3.map(ng.groupby("dr3_source_id").size()).fillna(0).astype("Int64")
    d = d.sort_values(["png", "edr3"]).reset_index(drop=True)
    return d, dict(chornay_rel05=len(cw), gonzalez_ab=len(gs), union=len(d),
                   both=int((d.in_cw & d.in_gs).sum()),
                   cw_only=int((d.in_cw & ~d.in_gs).sum()),
                   gs_only=int((~d.in_cw & d.in_gs).sum()),
                   mapped=int(d.source_id.notna().sum()),
                   disputed=int(d.disputed_counterpart.sum()),
                   same_id=int((d.source_id == d.edr3).sum()))


SOURCE_FIELDS = (
    "source_id, ra, dec, ref_epoch, parallax, parallax_error, pmra, pmdec, "
    "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, "
    "ruwe, astrometric_excess_noise, ipd_gof_harmonic_amplitude, "
    "ipd_frac_multi_peak, astrometric_gof_al, astrometric_n_good_obs_al, "
    "phot_g_n_obs, radial_velocity, radial_velocity_error, teff, logg, ag, "
    "tentative_parallax_bias"
)


def gaia_sources(ids, tag="sources"):
    """DR4 main catalogue plus the uniform single-star astrometry.

    gaia_source suppresses several diagnostics when an orbit replaces the
    five-parameter solution, so ruwe and friends come from
    all_source_astrometry for every row alike.
    """
    ids = sorted(str(i) for i in ids if isinstance(i, str) or np.isfinite(i))
    out = []
    for i in range(0, len(ids), 800):
        chunk = ",".join(ids[i:i + 800])
        main = tap(f"SELECT {SOURCE_FIELDS} FROM gaiadr4.gaia_source "
                   f"WHERE source_id IN ({chunk})", tag)
        single = tap(
            "SELECT source_id, ruwe AS ruwe_single, "
            "astrometric_excess_noise AS excess_single, "
            "ipd_gof_harmonic_amplitude AS ipd_harm_single, "
            "ipd_frac_multi_peak AS ipd_multi_single, "
            "astrometric_gof_al AS gof_al_single, "
            "parallax AS parallax_single, parallax_error AS parallax_single_error "
            f"FROM gaiadr4.all_source_astrometry WHERE source_id IN ({chunk})",
            tag + "-single",
        )
        flags = tap(
            "SELECT source_id, non_single_star, has_epoch_astrometry, "
            "has_epoch_photometry, has_epoch_rv "
            f"FROM gaiadr4.all_source_flags WHERE source_id IN ({chunk})",
            tag + "-flags",
        )
        out.append(main.merge(single, on="source_id", how="left", validate="1:1")
                   .merge(flags, on="source_id", how="left", validate="1:1"))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


# --- jones ---
import hashlib
import io
import re

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u


URL = "https://www.drdjones.net/bcspn/"
TABLES = ["post-CE", "extragalactic", "composite", "pre-PN", "long period",
          "IR excess", "visual", "possible PN", "possible triples",
          "unlikely trinaries", "non-detections"]


def _period(value):
    text = str(value).strip().lstrip("~≈")
    m = re.match(r"^([0-9.]+)", text)
    return float(m.group(1)) if m and text not in ("–", "-", "") else np.nan


def catalogue():
    raw = fetch(URL, "jones", check=b"binary")
    tables = pd.read_html(io.StringIO(raw.decode("utf-8", "replace")), flavor="bs4")
    rows = []
    for i, table in enumerate(tables):
        table.columns = [str(c).strip() for c in table.columns]
        if "PN" not in table.columns:
            continue
        for _, r in table.iterrows():
            name = str(r["PN"]).strip()
            if not name or name == "nan":
                continue
            flag = ""
            while name.startswith("*"):
                flag, name = flag + "*", name[1:].strip()
            period = np.nan
            for col in ("Orbital period (days)", "Period (days)"):
                if col in table.columns:
                    period = _period(r[col])
                    break
            ra = dec = np.nan
            try:
                c = SkyCoord(f"{r['RA']} {r['Dec']}", unit=(u.hourangle, u.deg))
                ra, dec = float(c.ra.deg), float(c.dec.deg)
            except Exception:
                pass
            rows.append(dict(table=TABLES[i] if i < len(TABLES) else str(i),
                             name=name, flag=flag, ra=ra, dec=dec, period=period,
                             refs=str(r.get("References", ""))[:200]))
    d = pd.DataFrame(rows)
    return d, dict(url=URL, sha256=hashlib.sha256(raw).hexdigest(),
                   rows=len(d), tables=len(tables))


def normalize(name):
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def match(sample, jones, radius_arcsec=30.0):
    """Name first, then position. Name collisions like M 3-4 / M 3-42 die here.

    A positional match still needs the names to be compatible or the nebula
    to be the only Jones entry nearby, since crowded fields put unrelated
    nebulae within half an arcminute of each other.
    """
    by_name = {}
    for _, r in jones.iterrows():
        by_name.setdefault(normalize(r["name"]), []).append(r)
    out = {}
    coords = jones.dropna(subset=["ra", "dec"])
    for s in sample.itertuples():
        hits = []
        for cand in (getattr(s, "name", None), getattr(s, "name_gs", None),
                     getattr(s, "png", None)):
            hits += by_name.get(normalize(cand), []) if isinstance(cand, str) else []
        if not hits and np.isfinite(s.ra_cat):
            sep = np.hypot((coords.ra - s.ra_cat) * np.cos(np.radians(s.dec_cat)),
                           coords.dec - s.dec_cat) * 3600
            near = coords[sep < radius_arcsec]
            if len(near) == 1:
                hits = [near.iloc[0]]
        if hits:
            seen, unique = set(), []
            for h in hits:
                key = (h["table"], h["name"])
                if key not in seen:
                    seen.add(key)
                    unique.append(h)
            out[s.edr3] = unique
    return out



# --- census ---
import pandas as pd


PRIMARY = ["nss_two_body_orbit", "nss_acceleration_astro", "nss_non_linear_spectro",
           "nss_multiple_orbits", "vari_eclipsing_binary", "vari_compact_companion",
           "vari_classifier_result", "vari_classifier_feature",
           "rvs_two_body_orbit", "nss_multiplicity"]
SENSITIVITY = ["nss_masses", "nss_resolved_pair", "nss_vim_fl",
               "nss_two_body_orbit_supp", "nss_acceleration_astro_supp",
               "nss_multiple_orbits_supp", "nss_resolved_pair_supp"]
# Correlation blobs are large and nothing downstream uses them.
DROP = ["solution_id", "correlations", "harmonic_model_params_g",
        "harmonic_model_params_g_error", "harmonic_model_params_bp",
        "harmonic_model_params_bp_error", "harmonic_model_params_rp",
        "harmonic_model_params_rp_error"]


def query(ids, tables=PRIMARY + SENSITIVITY, schema="gaiadr4", tag="census"):
    ids = sorted(str(i) for i in ids)
    found = {}
    for table in tables:
        parts = []
        for i in range(0, len(ids), 250):
            chunk = ",".join(ids[i:i + 250])
            parts.append(tap(f"SELECT * FROM {schema}.{table} "
                             f"WHERE source_id IN ({chunk})", f"{tag}-{schema}-{table}"))
        d = pd.concat([p for p in parts if len(p.columns)], ignore_index=True)
        d = d.drop(columns=[c for c in DROP if c in d.columns])
        if "flags" in d.columns:
            d["flags"] = pd.to_numeric(d["flags"], errors="coerce").astype("Int64")
        found[table] = d.sort_values("source_id").reset_index(drop=True) if len(d) else d
        print(schema, table, len(d), d.source_id.nunique() if len(d) else 0, flush=True)
    return found


def dr3(ids):
    return query(ids, ["nss_two_body_orbit", "vari_eclipsing_binary",
                       "nss_acceleration_astro", "nss_non_linear_spectro"],
                 schema="gaiadr3", tag="dr3")



# --- epochs ---
import numpy as np
import pandas as pd


def _vector(x):
    return np.array(str(x).strip("()").split(","), float)


def along_scan(table, flags=None):
    """Transit medians keyed by source: t, scan, parallax factor, AL, sigma, n, nss.

    `flags` is the DataLink EPOCH_FLAGS_NSS table. A source with flags keeps
    only the transits and CCDs the non-single-star pipeline used, which can
    be far fewer than AGIS kept; a source without them falls back to AGIS.
    """
    flagged = {}
    if flags is not None and len(flags):
        for z in flags.itertuples():
            if str(z.al_used).strip() == "true":
                flagged.setdefault(str(z.source_id), {})[str(z.transit_id)] = np.array(
                    [u.strip() == "true"
                     for u in str(z.al_ccd_used).strip("()").split(",")])
    out = {}
    for sid, t in table.groupby("source_id"):
        rows = []
        source_flags = flagged.get(str(sid))
        for z in t.itertuples():
            if source_flags is not None:
                ok = source_flags.get(str(z.transit_id))
                if ok is None:
                    continue
                ok = ok.copy()
            else:
                ok = np.array([u.strip() == "true"
                               for u in str(z.used_by_agis_al).strip("()").split(",")])
            ok[0] = False  # SM errors are badly underestimated; AF1-AF9 only
            if not ok.any():
                continue
            a, sig = _vector(z.centroid_pos_al), _vector(z.centroid_pos_error_al)
            theta = _vector(z.scan_pos_angle)
            dt = (_vector(z.obs_time_tcb) + float(z.obs_time_bary_corr)) / 86400e9
            pf = float(z.parallax_factor_al)
            ok &= np.isfinite(a + sig + theta + dt + pf) & (sig > 0)
            if not ok.any():
                continue
            rows.append([np.median(dt[ok]), np.median(theta[ok]), pf,
                         np.median(a[ok]),
                         max(0.05, np.median(sig[ok]) / np.sqrt(ok.sum())),
                         int(ok.sum()), int(source_flags is not None)])
        if rows:
            out[str(sid)] = np.array(sorted(rows))
    return out


def photometry(table, band="g"):
    """Visits keyed by source: t (TCB d), flux, flux error, magnitude."""
    out = {}
    need = [f"{band}_obs_time", f"{band}_flux", f"{band}_flux_error", f"{band}_mag",
            f"{band}_n_obs"]
    if not set(need) <= set(table.columns):
        return out
    for sid, t in table.groupby("source_id"):
        d = pd.DataFrame({c: pd.to_numeric(t[c], errors="coerce") for c in need})
        d.columns = ["t", "flux", "ferr", "mag", "n"]
        d = d[(d.n >= 5) & (d.flux > 0) & (d.ferr > 0)].dropna().sort_values("t")
        if len(d):
            out[str(sid)] = d[["t", "flux", "ferr", "mag"]].to_numpy(float)
    return out


def radial_velocities(table):
    out = {}
    if "radial_velocity" not in table.columns:
        return out
    for sid, t in table.groupby("source_id"):
        d = pd.DataFrame(dict(
            t=pd.to_numeric(t.obs_time_rv, errors="coerce"),
            rv=pd.to_numeric(t.radial_velocity, errors="coerce"),
            e=pd.to_numeric(t.radial_velocity_error, errors="coerce"),
            valid=t.rv_validity_flag.astype(str).isin(["true", "True", "1"]),
        ))
        d = d[d.valid & (d.e > 0)].dropna().sort_values("t")
        if len(d):
            out[str(sid)] = d[["t", "rv", "e"]].to_numpy(float)
    return out


def to_mjd_tdb(t_tcb_days):
    """TCB days since JD 2455197.5 to MJD TDB, for ground-based comparison."""
    from astropy.time import Time

    return Time(np.asarray(t_tcb_days, float) + 2455197.5, format="jd", scale="tcb").tdb.mjd
