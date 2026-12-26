"""Assemble the Peter Pan SPHEREx sample from public archives.

Usage: ``python sample.py CACHE_DIR``

The run writes ``data/sample.csv`` beside this file. It reads two committed
inputs from that ``data/`` directory: ``ben_matches.csv``, the stars recovered
from Ben et al.'s figure (one row per star, with at least ``GaiaDR2``,
``Cluster`` and ``age_myr``, plus ``mass`` and ``status`` when available), and
``confirmed.csv``, the Silverberg et al. / Wang et al. confirmed systems,
where blended doubles occupy one row per component. Everything else comes
from the archives and is cached under ``CACHE_DIR``, so a rerun doesn't repeat
a download. Importing this module downloads nothing.

The cluster side follows the exploratory reconstruction of Ben et al.'s
selection. Cantat-Gaudin et al. 2020 members of Ben et al.'s 32 clusters with
``proba >= 0.7`` are cross-matched to 2MASS and AllWISE, given PARSEC masses,
and flagged for Class II, W3 and W4 excess. Four groups then make the sample:

- ``old``: stars in clusters older than 10 Myr that show any of those three
  excesses, plus every figure-matched star, deduplicated by Gaia DR2 id.
  Reconstruction rows win, then rows that failed only the mass cuts, then a
  bare Cantat-Gaudin row carrying the figure's cluster, age and mass.
- ``young``: Class II members of clusters younger than 10 Myr.
- ``diskless``: for each old and young star, in that order, the nearest
  still-unused same-cluster member with no excess and ``chiW3 < 3``. The
  matching is greedy, so a star gets no control when its cluster runs out.
- ``confirmed``: one row per Silverberg/Wang system, using its first
  component's coordinates. These systems get no cluster control.

Downloads go through ``curl`` rather than Python, whose SSL stack doesn't work
in the environment this was written in. VizieR is queried at its Harvard
mirror because CDS Strasbourg was down when the data were first fetched.

A few details of the original scripts are worth stating plainly, because they
aren't obvious from the cuts alone. Cantat-Gaudin membership isn't unique, so
a star in both RSG 7 and RSG 8 keeps both rows through the cross-match and
the excess flags; deduplication later takes whichever row came first, which
isn't always the cluster the figure named. Masses come from each star's own
parallax, not its cluster distance, and no colour-magnitude distance cut is
applied afterwards. The photospheric K-W3 colours are the final hand-set
values from the exploratory work, described there as roughly the 25th
percentile of well-measured old stars in each temperature bin. They aren't
recomputed here, since deriving them from the same stars being classified
would make the selection move with the input catalogue.
"""

import argparse
import hashlib
import io
import re
import subprocess
from pathlib import Path
from urllib.parse import urljoin

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
VIZIER = (
    "https://vizier.cfa.harvard.edu/viz-bin/votable"
    "?-source=J/A%2BA/640/A1/nodup&-out.max=unlimited&-out.form=tsv&-out.all"
)
IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
PARSEC_CMD = "https://stev.oapd.inaf.it/cgi-bin/cmd_3.8"

# Ben et al. Table 1, in table order. The order matters: the reconstruction
# stacks clusters this way, so it decides which of two memberships a
# duplicated star keeps. Disk fractions and uncertainties from the table
# aren't used in the selection, so they don't appear here.
BEN_TABLE = """\
cluster,ra,dec,logage,dist_pc,av
IC 348,56.132,32.159,6.43,325,1.91
NGC 1980,83.810,-5.924,6.69,387,0.70
UBC 17a,83.422,-1.671,6.74,363,0.80
Alessi 20,2.593,58.742,6.77,433,0.60
Collinder 69,83.792,9.813,6.77,406,0.25
UBC 17b,83.195,-1.585,6.81,421,0.05
Gulliver 6,83.278,-1.652,6.90,422,0.25
ASCC 19,81.982,-1.987,6.96,361,0.13
ASCC 16,81.198,1.655,7.02,352,0.20
Pozzo 1,122.374,-47.335,7.10,351,0.07
ASCC 127,347.205,64.974,7.16,380,0.43
RSG 8,344.983,59.371,7.18,452,0.53
UPK 422,88.007,-7.543,7.23,302,0.26
RSG 7,344.190,59.363,7.28,428,0.57
NGC 2232,96.888,-4.749,7.32,326,0.01
NGC 3228,155.378,-51.814,7.33,491,0.08
UPK 640,250.260,-39.494,7.33,176,0.40
BH 164,222.311,-66.465,7.37,423,0.17
IC 4665,266.554,5.615,7.37,349,0.45
NGC 2547,122.525,-49.198,7.40,392,0.14
Collinder 140,110.882,-31.966,7.41,386,0.00
NGC 2451B,116.128,-37.954,7.42,368,0.18
Trumpler 10,131.943,-42.566,7.44,437,0.00
RSG 5,303.482,45.574,7.47,340,0.01
Collinder 135,109.362,-37.044,7.48,305,0.01
UPK 535,127.025,-50.899,7.49,329,0.07
Platais 8,136.718,-58.685,7.62,135,0.14
IC 2391,130.292,-52.991,7.70,152,0.04
NGC 2451A,115.736,-38.264,7.70,194,0.00
IC 2602,160.613,-64.426,7.73,152,0.03
Platais 9,139.241,-43.862,7.74,183,0.00
Melotte 22,56.601,24.114,7.97,136,0.18
"""

TEFF_EDGES = (0, 3200, 3600, 4000, 4500, 5200, 6500, 20000)
KW3_PHOT = (0.57, 0.33, 0.22, 0.13, 0.10, 0.05, 0.03)

COLUMNS = (
    "id group ra dec cluster age mass teff gmag bp_rp gaia_dr2 j h k w1 w2 "
    "w3 w4 w1e w2e cc_flags proba dist av in_fig in_recon exW3 exW4 CII "
    "matched_to age_text name source ben13 n_components figure_status"
).split()


def ben_clusters():
    """Ben et al.'s 32 clusters, with Cantat-Gaudin names and ages in Myr."""
    d = pd.read_csv(io.StringIO(BEN_TABLE))
    d["cg_name"] = d.cluster.str.replace(" ", "_")
    d["age_myr"] = 10 ** (d.logage - 6)
    return d


# Selection predicates. These take scalars, arrays or Series alike, and a
# missing magnitude simply fails the comparisons it takes part in.

def mass_keep(mass, dist_pc):
    """Mass and completeness cuts for one cluster at ``dist_pc``.

    Every cluster keeps masses below 2 Msun. Clusters beyond 250 pc also lose
    their lightest stars, because 2MASS and WISE wouldn't have seen disks
    around them anyway; the floor rises again beyond 400 pc. All three
    comparisons are strict, and a cluster at exactly 250 or 400 pc gets the
    shallower floor.
    """
    keep = mass < 2
    if dist_pc > 400:
        keep = keep & (mass > 0.45)
    elif dist_pc > 250:
        keep = keep & (mass > 0.4)
    return keep


def teff_bin(teff):
    """Index of the right-closed temperature bin, or -1 when there isn't one."""
    x = np.asarray(teff, dtype=float)
    b = np.searchsorted(TEFF_EDGES, x, side="left") - 1
    b = np.where((x > TEFF_EDGES[0]) & (x <= TEFF_EDGES[-1]), b, -1)
    return int(b) if b.ndim == 0 else b


def photospheric_kw3(teff):
    """Adopted photospheric K-W3 for a temperature; NaN outside 0-20000 K."""
    b = np.asarray(teff_bin(teff))
    out = np.full(b.shape, np.nan)
    out[b >= 0] = np.asarray(KW3_PHOT)[b[b >= 0]]
    return float(out) if out.ndim == 0 else out


def excess_chi(mag, err, model_mag):
    """Excess flux over ``model_mag``, in units of the magnitude error.

    The error is converted to flux at the observed magnitude rather than the
    model one, which is how the exploratory scripts did it. A bright excess
    therefore gets a slightly larger denominator than a model-based error
    would give it.
    """
    flux = 10 ** (-0.4 * mag)
    return (flux - 10 ** (-0.4 * model_mag)) / (flux * np.log(10) / 2.5 * err)


def class_ii(h, k, w1, w2):
    """The H-K against W1-W2 Class II wedge, with its W1 brightness limit."""
    hk, w = h - k, w1 - w2
    return (hk > 0) & (hk > -1.76 * w + 0.9) & (hk < (0.55 / 0.16) * w - 0.85) & (w1 <= 13.0)


def w3_excess(j, k, w3, w3_err, teff):
    """W3 excess: 5 sigma over the photosphere, red in J-W3, and well measured."""
    chi = excess_chi(w3, w3_err, k - photospheric_kw3(teff))
    return (chi >= 5) & (j - w3 >= 3) & (w3_err < 0.2)


def w4_excess(k, w4, w4_err, teff):
    """W4 excess, taking photospheric K-W4 as K-W3 plus 0.12 mag."""
    chi = excess_chi(w4, w4_err, k - photospheric_kw3(teff) - 0.12)
    return (chi >= 5) & (k - w4 >= 3.55) & (w4_err < 0.2)


def _curl(dest, args, looks_right):
    """Fetch ``dest`` once, promoting the file only when ``looks_right`` agrees.

    Archives happily return error pages with a success status, so a cached
    file has to have passed a cheap content check before later runs trust it.
    """
    dest = Path(dest)
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    subprocess.run(["curl", "-sSL", "--fail", "-o", str(part), *args], check=True)
    if not looks_right(part):
        head = part.read_bytes()[:300]
        part.unlink()
        raise ValueError(f"{dest.name} didn't look like the expected archive reply: {head!r}")
    part.replace(dest)
    return dest


def load_members(cache, clusters=None):
    """Cantat-Gaudin et al. 2020 members of the 32 clusters, proba >= 0.7.

    The ``nodup`` table is the whole catalogue, around 180 MB of VOTable
    despite the ``-out.form=tsv`` in the original query. Its rows already
    start at proba 0.7, so the explicit cut doesn't remove anything today.
    Membership still isn't unique across clusters, and the catalogue's own
    row order is preserved because later first-row choices depend on it.
    """
    from astropy.table import Table

    clusters = ben_clusters() if clusters is None else clusters
    path = _curl(
        Path(cache) / "cg2020_nodup.vot",
        ["--max-time", "1800", VIZIER],
        lambda p: b"VOTABLE" in p.read_bytes()[:500],
    )
    d = Table.read(path, format="votable").to_pandas()
    for c in d.select_dtypes(include=[object]):
        d[c] = d[c].apply(lambda x: x.decode() if isinstance(x, bytes) else x)
    d = d[d.Cluster.isin(clusters.cg_name) & (d.proba >= 0.7)].reset_index(drop=True)
    if set(d.Cluster) != set(clusters.cg_name):
        raise ValueError(f"expected all 32 clusters, got {sorted(set(d.Cluster))}")
    return d


TAP_TABLES = {
    "tmass": (
        "fp_psc",
        "fp_psc.ra,fp_psc.dec,designation,j_m,j_msigcom,h_m,h_msigcom,k_m,"
        "k_msigcom,ph_qual,cc_flg,bl_flg,prox,jdate",
        {"ph_qual": str, "cc_flg": str, "designation": str},
    ),
    "allwise": (
        "allwise_p3as_psd",
        "allwise_p3as_psd.ra,allwise_p3as_psd.dec,designation,w1mpro,w1sigmpro,"
        "w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,w4sigmpro,ph_qual,cc_flags,"
        "ext_flg,var_flg,w1snr,w2snr,w3snr,w4snr,w1rchi2,w2rchi2,w3rchi2,w4rchi2",
        {"ph_qual": str, "cc_flags": str, "designation": str},
    ),
}


def fetch_ir(members, cache):
    """Upload member positions to IRSA and fetch 2MASS and AllWISE neighbours.

    The TAP circle is a generous 0.0014 degrees, about 5 arcsec, because the
    real 1 arcsec nearest-neighbour choice happens locally in
    :func:`crossmatch_ir`. Cache names carry a hash of the uploaded positions
    and the query, since ``idx`` means nothing once the member list changes.
    """
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    upload = cache / "upload_members.csv"
    pd.DataFrame(
        {"idx": range(len(members)), "ra": members.RA_ICRS, "dec": members.DE_ICRS}
    ).to_csv(upload, index=False)
    out = {}
    for name, (table, cols, dtypes) in TAP_TABLES.items():
        query = (
            f"SELECT TAP_UPLOAD.t.idx AS idx, {cols} FROM {table} "
            "WHERE CONTAINS(POINT(ra,dec), "
            "CIRCLE(TAP_UPLOAD.t.ra, TAP_UPLOAD.t.dec, 0.0014))=1"
        )
        digest = hashlib.sha256(upload.read_bytes() + query.encode()).hexdigest()[:12]
        path = _curl(
            cache / f"irsa_{name}_{digest}.csv",
            [
                "--max-time", "900",
                "-F", "UPLOAD=t,param:table",
                "-F", f"table=@{upload}",
                "-F", "FORMAT=csv",
                "-F", f"QUERY={query}",
                IRSA_TAP,
            ],
            lambda p: p.read_bytes()[:4] == b"idx,",
        )
        out[name] = pd.read_csv(path, dtype=dtypes)
    return out["tmass"], out["allwise"]


def nearest(members, catalogue, radius=1.0):
    """Closest catalogue row per member ``idx``, within ``radius`` arcsec.

    Separations use the flat-sky approximation of the original scripts, with
    no wrap in right ascension. None of the 32 clusters sits near 0 degrees,
    so the missing wrap can't bite here.
    """
    d = catalogue.merge(members[["idx", "RA_ICRS", "DE_ICRS"]], on="idx")
    d["sep"] = (
        np.hypot((d.ra - d.RA_ICRS) * np.cos(np.deg2rad(d.DE_ICRS)), d.dec - d.DE_ICRS)
        * 3600
    )
    d = d.sort_values("sep", kind="stable").drop_duplicates("idx")
    return d[d.sep <= radius].drop(columns=["RA_ICRS", "DE_ICRS"])


def crossmatch_ir(members, tmass, allwise):
    """Join 1 arcsec 2MASS and AllWISE matches and apply the quality cuts.

    A star needs both catalogues, errors under 0.2 mag in J, H, K, W1 and W2,
    and an A or B AllWISE quality flag in W1 and W2. W3 and W4 errors aren't
    cut yet, since requiring them here would shrink the denominator for every
    other indicator; the excess predicates check them individually. The
    2MASS quality flag was printed but never cut on, and it still isn't.
    """
    m = members.copy()
    m["idx"] = range(len(m))
    shared = ["ra", "dec", "designation", "ph_qual", "sep"]
    t = nearest(m, tmass).rename(columns={c: c + "_t" for c in shared})
    w = nearest(m, allwise).rename(columns={c: c + "_w" for c in shared})
    d = m.merge(t, on="idx").merge(w, on="idx")
    errs = ["j_msigcom", "h_msigcom", "k_msigcom", "w1sigmpro", "w2sigmpro"]
    ok = (d[errs] < 0.2).all(1) & d.ph_qual_w.str[:2].str.fullmatch(r"[AB]{2}").fillna(False)
    return d[ok].reset_index(drop=True)


# The CMD 3.8 form exactly as the exploratory run submitted it: PARSEC v1.2S,
# Z = 0.0152, log age 6.40 to 8.00 in steps of 0.01, Gaia DR2 + Tycho2 +
# 2MASS magnitudes and no extinction, because the cluster A_V comes off the
# observations instead. Fields the isochrone request ignores stay in, since
# the form expects them.
PARSEC_FORM = dict(
    cmd_version="3.8", track_parsec="parsec_CAF09_v1.2S", track_omegai="0.00",
    track_colibri="parsec_CAF09_v1.2S_S_LMC_08_web", track_postagb="no",
    n_inTPC="10", eta_reimers="0.2", kind_interp="1", kind_postagb="-1",
    photsys_version="YBCnewVega",
    photsys_file="YBC_tab_mag_odfnew/tab_mag_gaiaDR2_tycho2_2mass.dat",
    dust_sourceM="dpmod60alox40", dust_sourceC="AMCSIC15", kind_mag="2",
    kind_dust="0", extinction_av="0.0", extinction_coeff="constant",
    extinction_curve="cardelli", kind_LPV="4", isoc_isagelog="1",
    isoc_agelow="1.0e9", isoc_ageupp="1.0e10", isoc_dage="0.0",
    isoc_lagelow="6.40", isoc_lageupp="8.00", isoc_dlage="0.01",
    isoc_ismetlog="0", isoc_zlow="0.0152", isoc_zupp="0.0152", isoc_dz="0.0",
    isoc_metlow="-2", isoc_metupp="0.3", isoc_dmet="0.0", output_kind="0",
    output_evstage="1", lf_maginf="-15", lf_magsup="20", lf_deltamag="0.5",
    sim_mtot="1.0e4", imf_file="tab_imf/imf_kroupa_orig.dat",
    submit_form="Submit",
)

ISO_COLUMNS = (
    "Zini MH logAge Mini int_IMF Mass logL logTe logg label McoreTP C_O "
    "period0 period1 period2 period3 period4 pmode Mloss tau1m X Y Xc Xn Xo "
    "Cexcess Z mbolmag Gmag G_BPmag G_RPmag B_Tmag V_Tmag Jmag Hmag Ksmag"
).split()


def load_parsec(cache):
    """Fetch the PARSEC isochrones if needed, then read the young phases.

    CMD doesn't return the table directly. It answers with a page linking to
    a temporary ``.dat`` file that the server deletes within a couple of
    hours, so the link is followed in the same run and only the table itself
    is cached.
    """
    cache = Path(cache)
    dest = cache / "parsec.dat"
    if not dest.exists():
        cache.mkdir(parents=True, exist_ok=True)
        page = cache / "parsec_out.html"
        args = ["curl", "-sSL", "--fail", "--max-time", "600", "-o", str(page)]
        for key, value in PARSEC_FORM.items():
            args += ["-F", f"{key}={value}"]
        subprocess.run([*args, PARSEC_CMD], check=True)
        link = re.search(r'href=([^\s>]*\.dat)', page.read_text(errors="replace"))
        if not link:
            raise ValueError("CMD reply didn't link to an isochrone table")
        _curl(
            dest,
            ["--max-time", "600", urljoin(PARSEC_CMD, link.group(1).strip("\"'"))],
            lambda p: p.read_bytes()[:200].startswith(b"# File generated by CMD"),
        )
    return read_parsec(dest)


def read_parsec(path):
    """Isochrone table restricted to the pre-main-sequence and main sequence."""
    d = pd.read_csv(path, sep=r"\s+", comment="#", names=ISO_COLUMNS)
    return d[d.label <= 1]


def assign_masses(d, iso, clusters=None):
    """Give each star the mass of its nearest isochrone point in the CMD.

    Each cluster uses the isochrone at Ben et al.'s log age, which the 0.01
    grid hits exactly. Absolute G comes from the star's own parallax and the
    cluster extinction, with the Cardelli coefficients CMD reports for its
    filters (0.83139 in G, 1.09909 and 0.63831 in BP and RP). The distance
    scales 0.35 mag in G against 0.18 in BP-RP; a comment in the original
    script said 0.3 and 0.15, but 0.35 and 0.18 are what it actually ran.
    A star without BP-RP is matched on G alone, the resulting ``cmd_dist``
    isn't cut on, and the stored mass is the isochrone's initial mass.
    """
    clusters = ben_clusters() if clusters is None else clusters
    d = d.copy()
    for c in ("mass", "teff_iso", "cmd_dist", "age_myr", "dist_pc", "av"):
        d[c] = np.nan
    for r in clusters.itertuples():
        s = d[d.Cluster == r.cg_name]
        if s.empty:
            continue
        ii = iso[np.abs(iso.logAge - r.logage) < 0.005].drop_duplicates("Mini")
        if ii.empty:
            raise ValueError(f"no PARSEC isochrone at log age {r.logage}")
        mg = s.Gmag - (10 - 5 * np.log10(s.Plx)) - 0.83139 * r.av
        colour = s["BP-RP"] - (1.09909 - 0.63831) * r.av
        dg = (mg.values[:, None] - ii.Gmag.values[None, :]) / 0.35
        dc = (colour.values[:, None] - (ii.G_BPmag - ii.G_RPmag).values[None, :]) / 0.18
        dist = np.hypot(dg, np.nan_to_num(dc))
        j = np.nanargmin(dist, axis=1)
        d.loc[s.index, "mass"] = ii.Mini.values[j]
        d.loc[s.index, "teff_iso"] = 10 ** ii.logTe.values[j]
        d.loc[s.index, "cmd_dist"] = dist[np.arange(len(s)), j]
        d.loc[s.index, ["age_myr", "dist_pc", "av"]] = r.age_myr, r.dist_pc, r.av
    return d


def reconstruct(members_mass, clusters=None):
    """Apply the mass cuts cluster by cluster and flag the three excesses.

    Clusters are stacked in Ben et al. Table 1 order. That order carries
    through to the sample, where it settles duplicated memberships and the
    order in which young stars claim their controls.
    """
    clusters = ben_clusters() if clusters is None else clusters
    parts = []
    for r in clusters.itertuples():
        s = members_mass[members_mass.Cluster == r.cg_name]
        parts.append(s[mass_keep(s.mass, r.dist_pc)])
    d = pd.concat(parts).reset_index(drop=True)
    d["tb"] = teff_bin(d.teff_iso)
    d["KW3_phot"] = photospheric_kw3(d.teff_iso)
    d["KW4_phot"] = d.KW3_phot + 0.12
    d["chiW3"] = excess_chi(d.w3mpro, d.w3sigmpro, d.k_m - d.KW3_phot)
    d["chiW4"] = excess_chi(d.w4mpro, d.w4sigmpro, d.k_m - d.KW4_phot)
    d["exW3"] = w3_excess(d.j_m, d.k_m, d.w3mpro, d.w3sigmpro, d.teff_iso)
    d["exW4"] = w4_excess(d.k_m, d.w4mpro, d.w4sigmpro, d.teff_iso)
    d["CII"] = class_ii(d.h_m, d.k_m, d.w1mpro, d.w2mpro)
    d["disk"] = d.exW3 | d.exW4 | d.CII
    return d


def _finite(row, column):
    value = row.get(column) if hasattr(row, "get") else None
    return float(value) if value is not None and pd.notna(value) and np.isfinite(value) else None


def _first_by_gaia(d):
    """First row per Gaia DR2 id, in the table's own order."""
    out = {}
    for _, row in d.iterrows():
        out.setdefault(int(row.GaiaDR2), row)
    return out


def _cluster_target(row, group, figure, recon_ids, matched_to=None):
    gid = int(row.GaiaDR2)
    target = dict.fromkeys(COLUMNS)
    target.update(
        id=f"g{gid}", group=group, ra=float(row.RA_ICRS), dec=float(row.DE_ICRS),
        cluster=str(row.Cluster), age=_finite(row, "age_myr"),
        mass=_finite(row, "mass"), teff=_finite(row, "teff_iso"),
        gmag=_finite(row, "Gmag"), bp_rp=_finite(row, "BP-RP"), gaia_dr2=gid,
        proba=_finite(row, "proba"), dist=_finite(row, "dist_pc"),
        av=_finite(row, "av"), in_fig=gid in figure, in_recon=gid in recon_ids,
        matched_to=matched_to,
        figure_status=figure.get(gid, {}).get("figure_status"),
    )
    for out, column in (
        ("j", "j_m"), ("h", "h_m"), ("k", "k_m"), ("w1", "w1mpro"),
        ("w2", "w2mpro"), ("w3", "w3mpro"), ("w4", "w4mpro"),
        ("w1e", "w1sigmpro"), ("w2e", "w2sigmpro"),
    ):
        target[out] = _finite(row, column)
    if "cc_flags" in row and pd.notna(row.cc_flags):
        target["cc_flags"] = str(row.cc_flags)
    for flag in ("exW3", "exW4", "CII"):
        if flag in row and pd.notna(row[flag]):
            target[flag] = bool(row[flag])
    return target


def _control_distance(pool, target):
    """Squared matching distance in mass, BP-RP and G.

    A figure star that only has a Cantat-Gaudin row may not have a mass, so
    that term drops out rather than costing the star its control. A missing
    BP-RP instead falls back to the cluster pool's median, as it did
    originally.
    """
    bp_rp = target["bp_rp"] if target["bp_rp"] is not None else pool["BP-RP"].median()
    dist = ((pool["BP-RP"] - bp_rp) / 0.3) ** 2 + ((pool.Gmag - target["gmag"]) / 1.0) ** 2
    if target["mass"] is not None:
        dist = dist + ((pool.mass - target["mass"]) / 0.15) ** 2
    return dist


def _confirmed_targets(confirmed):
    """One row per confirmed system, in the exploratory table's order.

    Systems sort by name and each keeps its first component, so a blended
    double appears once at component A's position with ``n_components`` set
    to 2. A system whose published age is only a limit gets 50 Myr in the
    numeric column, with ``age_text`` preserving what the source actually
    said. Masses keep the leading number of strings like "0.16 +0.03/-0.04".
    """
    targets = []
    for system, g in confirmed.groupby("system", sort=True):
        r = g.iloc[0]
        mass = re.match(r"\s*([0-9]*\.?[0-9]+)", str(r.mass_msun)) if pd.notna(r.mass_msun) else None
        target = dict.fromkeys(COLUMNS)
        target.update(
            id=f"c_{system}", group="confirmed",
            ra=float(r.ra_deg), dec=float(r.dec_deg),
            cluster=str(r.association_or_cluster) if pd.notna(r.association_or_cluster) else None,
            age=float(r.age_myr) if pd.notna(r.age_myr) else 50.0,
            age_text=str(r.age_text), mass=float(mass.group(1)) if mass else None,
            name=str(r["name"]), source=str(r.source),
            ben13=str(r.ben2026_13_status), n_components=len(g),
        )
        targets.append(target)
    return targets


def build_targets(replicated, members_mass, members, ben_matches, confirmed, clusters=None):
    """Assemble the four sample groups from tables already in hand.

    This step needs no network, which is what makes it testable against saved
    intermediate tables. ``replicated`` has passed the mass cuts and carries
    the excess flags, ``members_mass`` is the same cross-match before those
    cuts, and ``members`` is the bare Cantat-Gaudin membership. Figure stars
    are looked up in that order, and one that's in none of them is an error
    rather than a quiet omission.
    """
    clusters = ben_clusters() if clusters is None else clusters
    d = replicated.copy()
    d["disk"] = d.exW3 | d.exW4 | d.CII
    status = "status" if "status" in ben_matches else "figure_status"
    figure = {}
    for _, r in ben_matches.iterrows():
        figure[int(r.GaiaDR2)] = {
            "row": r,
            "figure_status": str(r[status]) if status in r and pd.notna(r[status]) else None,
        }
    if len(figure) != len(ben_matches):
        raise ValueError("ben_matches.csv has a repeated Gaia DR2 id")
    recon_ids = set(d[(d.age_myr > 10) & d.disk].GaiaDR2.astype(int))
    in_replicated, in_mass, in_members = map(_first_by_gaia, (d, members_mass, members))
    by_name = clusters.set_index("cg_name")

    targets = []
    for gid in sorted(recon_ids | set(figure)):
        row = in_replicated.get(gid, in_mass.get(gid))
        if row is None:
            if gid not in in_members:
                raise ValueError(f"figure star {gid} isn't a Cantat-Gaudin member")
            # The infrared cuts removed this star, so the figure supplies the
            # cluster, age and mass that the reconstruction couldn't.
            fig = figure[gid]["row"]
            row = in_members[gid].copy()
            row["Cluster"] = str(fig.Cluster).split(";")[0]
            row["age_myr"], row["mass"] = fig.age_myr, fig.get("mass", np.nan)
            if row.Cluster in by_name.index:
                row["dist_pc"] = by_name.loc[row.Cluster, "dist_pc"]
                row["av"] = by_name.loc[row.Cluster, "av"]
        targets.append(_cluster_target(row, "old", figure, recon_ids))

    used = {t["gaia_dr2"] for t in targets}
    young = d[(d.age_myr < 10) & d.CII].drop_duplicates("GaiaDR2")
    for _, row in young.iterrows():
        if int(row.GaiaDR2) not in used:
            targets.append(_cluster_target(row, "young", figure, recon_ids))
            used.add(int(row.GaiaDR2))

    # Controls come last among the cluster stars and are claimed greedily, so
    # old stars choose before young ones and nobody shares a control. A pool
    # member with no W3 measurement has no chiW3, so it doesn't qualify.
    pool = d[(~d.disk) & (d.chiW3 < 3)]
    controls = []
    for target in targets:
        s = pool[(pool.Cluster == target["cluster"]) & ~pool.GaiaDR2.isin(used)]
        dist = _control_distance(s, target).dropna() if not s.empty else s
        if len(dist) == 0:
            continue
        row = s.loc[dist.idxmin()]
        used.add(int(row.GaiaDR2))
        controls.append(
            _cluster_target(row, "diskless", figure, recon_ids, matched_to=target["id"])
        )

    rows = targets + controls + _confirmed_targets(confirmed)
    sample = pd.DataFrame(rows, columns=COLUMNS)
    # Nullable integers taken straight from the row dicts, because the
    # float column pandas infers from the confirmed rows' blanks has already
    # rounded the Gaia ids by the time a cast could rescue them.
    for c in ("gaia_dr2", "n_components"):
        sample[c] = pd.array([r[c] for r in rows], dtype="Int64")
    return sample


def main(cache, data_dir=None):
    """Run the full assembly and write ``data/sample.csv``."""
    data = Path(data_dir) if data_dir is not None else HERE / "data"
    clusters = ben_clusters()
    members = load_members(cache, clusters)
    tmass, allwise = fetch_ir(members, cache)
    members_mass = assign_masses(crossmatch_ir(members, tmass, allwise), load_parsec(cache), clusters)
    sample = build_targets(
        reconstruct(members_mass, clusters),
        members_mass,
        members,
        pd.read_csv(data / "ben_matches.csv"),
        pd.read_csv(data / "confirmed.csv", dtype={"system": str}),
        clusters,
    )
    sample.to_csv(data / "sample.csv", index=False)
    print(sample.group.value_counts().to_string())
    print(data / "sample.csv")
    return sample


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cache", help="directory for cached archive downloads")
    main(parser.parse_args().cache)
