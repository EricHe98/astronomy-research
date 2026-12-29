"""Pre-registered Tests A, B and C for the Peter Pan SPHEREx sample.

Usage: ``python analysis.py [--data-dir DIR] [--permutations N]``

The program reads the committed tables in ``data/`` -- ``sample.csv``,
``spherex.csv.gz``, ``wise.csv.gz``, ``allwise-quality.csv``, ``ben_matches.csv`` and
``confirmed.csv`` -- and writes ``results.csv``, ``spectra.csv``,
``epochs.csv`` and ``evidence.json`` back to the same directory. It
downloads nothing. One input still has to be committed by hand: the WISE
equal-energy response curves ``RSR-W1.EE.txt`` and ``RSR-W2.EE.txt``
(Jarrett et al. 2011), because ``archive.py`` doesn't fetch them. The run
stops with a clear error when they're missing rather than guessing a band
shape. Importing this module reads nothing.

The pre-registration fixed the tests before the full extraction, so this
file follows it even where a freer hand might choose otherwise. Empirical
photospheres come from the 12 nearest diskless controls in BP-RP and mass,
leave-one-out for the controls themselves, and the scale is fitted on
0.95-1.60 um only, never on the wavelengths where a disk would show.
Test A compares the figure-recovered old stars at 10-25 Myr against those
older than 25 Myr, using median permutation tests stratified by mass
tertile. Test B builds WISE epoch medians and synthetic SPHEREx W1/W2
magnitudes, with the zero point and scatter set by the diskless controls.
Test C flags severe blending and candidates whose excess the deblending
has already removed. Severely blended and deblended-away stars stay out
of the headline, and rim injections into diskless per-exposure fluxes say
how much disk the pipeline would have seen.

A few choices the pre-registration left open are worth stating here,
because they aren't visible in the output columns alone. Control scatter
means the robust 1.4826*MAD sigma of the diskless excesses, and a
detection threshold is the control median plus three of those sigmas; the
evidence also carries the plain standard deviation. Every ``ok`` SPHEREx
exposure enters a bin, including negative fluxes, since dropping them
would bias faint bins upward -- the exploratory script kept only
positive fluxes, and that's the one deliberate departure from it besides
the tie-breaking described next. Confirmed systems have no BP-RP in
``sample.csv`` and a few have no mass either, so their templates fall back
to mass and then to the published effective temperature in
``confirmed.csv``, with ``template_match`` recording which rung each star
used. Ben et al.'s variables are the stars carrying a figure age and
Delta-W2: 23 in ``ben_matches.csv`` (``fig_age``) and 9 confirmed systems
(``ben_fig_age_myr``), which together make the pre-registered 32. The
Park class and Stetson flag from the figure recovery ride along in the
results so that call can be audited.

Tiers come from the pre-registered rules applied to the computed numbers,
never from a hand-typed verdict. Where the rules need an operational
meaning -- what it is for a sensitivity check to survive, or for a
neighbour to be able to supply a WISE excess -- the constant lives at the
top of this file and the definition is copied into ``evidence.json``.
"""

import argparse
import ast
import json
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent

# 0.02-dex bins from 0.74 um, as pre-registered. The last edge lands past
# 5.05 um, so 42 bins cover the SPHEREx range, and f46 (4.4-5.0 um by bin
# centre) holds the 4.56 and 4.78 um bins. The 5.00 um bin centre sits a
# hair past 5.0 and stays out, which matches the exploratory code.
BINS = 10 ** np.arange(np.log10(0.74), np.log10(5.05) + 0.02, 0.02)
CENT = np.sqrt(BINS[:-1] * BINS[1:])
SCALE_BINS = (CENT >= 0.95) & (CENT <= 1.60)
BANDS = {"f22": (2.0, 2.4), "f35": (3.2, 3.8), "f46": (4.4, 5.0)}
N_TEMPLATE = 12
RIM_TEMPERATURES = np.arange(250.0, 2200.0 + 1, 10.0)

# Simultaneous dichroic pairs, confirmed against the pilot inventory:
# D1/D4 sees 2.4-3.8 um against 0.74-1.12, D2/D5 sees 3.8-4.44, and D3/D6
# sees 4.41-5.01 um. The pair that checks f35 is therefore D1/D4, and the
# pair that checks f46 is D3/D6.
PAIRS = ((1, 4), (2, 5), (3, 6))
PAIR_FOR = {"f35": "D1/D4", "f46": "D3/D6"}

# Test C thresholds, exactly as pre-registered, plus the two numbers the
# deblended-away proxy needs. A neighbour "can supply" a claimed W3 or W4
# excess when its fitted 3.5 um flux, extrapolated as a blackbody at the
# target temperature, reaches at least half of that excess. W3 neighbours
# count within 12 arcsec and W4 neighbours within 18, roughly the WISE
# beams. The per-band supply ratios stay in results.csv, so a stricter
# reading doesn't need a rerun.
BLEND_CLOSE_ARCSEC, BLEND_CLOSE_FRACTION = 6.0, 0.20
BLEND_WIDE_FRACTION = 0.40
WISE_SUPPLY_FRACTION = 0.5
WISE_BANDS = {
    "W1": dict(wavelength=3.353, zero_point_jy=309.54),
    "W2": dict(wavelength=4.603, zero_point_jy=171.787),
    "W3": dict(wavelength=11.561, zero_point_jy=31.674, radius=12.0),
    "W4": dict(wavelength=22.088, zero_point_jy=8.363, radius=18.0),
}

# Test B epoch rules. WISE visits and SPHEREx seasons both split on gaps
# longer than 60 days. An epoch needs three WISE exposures or five SPHEREx
# exposures in a band, as the exploratory code had it.
EPOCH_GAP_DAYS = 60.0
WISE_SEPARATION_ARCSEC = 2.5
OUTBURST_SIGMA, OUTBURST_MAG = 3.0, 0.15

# What "survives a sensitivity" means for the tier rules: the check keeps
# the headline sign and at least half of the headline effect, with at
# least three stars on each side. A p-value cut here would punish a
# subsample mainly for being smaller.
SENSITIVITY_EFFECT_FRACTION = 0.5
MIN_GROUP = 3

INJECTION_TEMPERATURES = (600.0, 900.0, 1400.0)
INJECTION_F46 = (0.2, 0.5, 1.5)
SEED = 7

HEADLINE_GROUPS = ("young", "old_10_25", "old_25plus")
FIGURE_STATUSES = ("exact", "secure")


def robust_sigma(values):
    """1.4826*MAD of the finite values, or NaN when there are too few."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return float("nan")
    return float(1.4826 * np.median(np.abs(v - np.median(v))))


def _float(value):
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if np.isfinite(out) else None


def clean(obj):
    """JSON-safe copy: NumPy scalars unwrapped, non-finite floats to None."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        return float(obj) if np.isfinite(obj) else None
    if obj is pd.NA or obj is None:
        return None
    return obj


def summarize(values):
    """Median-centred summary of one quantity, for evidence.json."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return dict(n=0, median=None, q16=None, q84=None, q25=None, q75=None,
                    mean=None, std=None, robust_sigma=None, min=None, max=None)
    q = np.percentile(v, [16, 25, 50, 75, 84])
    return dict(
        n=len(v), median=float(q[2]), q16=float(q[0]), q84=float(q[4]),
        q25=float(q[1]), q75=float(q[3]), mean=float(np.mean(v)),
        std=float(np.std(v, ddof=1)) if len(v) > 1 else None,
        robust_sigma=robust_sigma(v), min=float(v.min()), max=float(v.max()),
    )


def _booleans(series):
    """True/False column that CSV round-trips may have turned to strings."""
    return series.map(
        lambda v: v if isinstance(v, (bool, np.bool_))
        else str(v).strip().lower() in ("true", "1", "yes")
        if pd.notna(v) and str(v).strip() != "" else False
    ).astype(bool)


def _require(frame, columns, name):
    missing = [c for c in columns if c not in frame.columns]
    if missing:
        raise ValueError(f"{name} is missing columns {missing}; it has {list(frame.columns)}")


def load_sample(data):
    """Read sample.csv and join the figure and confirmed-system metadata.

    Gaia ids, flags and ids all read as strings, because a numeric read
    rounds the 19-digit Gaia ids and turns a cc_flags of "0000" into 0.
    The join adds Ben's variable call, the Park class and Stetson flag
    behind it, and a published temperature for confirmed systems, which
    ``sample.py`` doesn't carry into the sample.
    """
    sample = pd.read_csv(
        data / "sample.csv",
        dtype=dict(id=str, group=str, cluster=str, gaia_dr2=str, cc_flags=str,
                   figure_status=str, matched_to=str, name=str, source=str,
                   ben13=str, age_text=str),
    )
    _require(sample, "id group ra dec cluster age mass bp_rp in_fig in_recon "
                     "exW3 exW4 CII figure_status".split(), "sample.csv")
    if sample.id.duplicated().any():
        raise ValueError("sample.csv has a repeated id")
    for c in ("in_fig", "in_recon", "exW3", "exW4", "CII"):
        sample[c] = _booleans(sample[c])
    sample["figure_status"] = [v if pd.notna(v) else None for v in sample.figure_status]

    ben_path = data / "ben_matches.csv"
    ben = pd.read_csv(ben_path, dtype=dict(GaiaDR2=str, park_class=str)) if ben_path.exists() \
        else pd.DataFrame(columns=["GaiaDR2"])
    by_gaia = {str(r.GaiaDR2): r for r in ben.itertuples()} if len(ben) else {}
    conf_path = data / "confirmed.csv"
    confirmed = pd.read_csv(conf_path, dtype=dict(system=str)) if conf_path.exists() \
        else pd.DataFrame(columns=["system"])
    by_system = {}
    for _, r in confirmed.iterrows():
        by_system.setdefault(str(r.system), r)

    extra = []
    for r in sample.itertuples():
        row = dict(park_class=None, stetson_var=False, ben_fig_age=np.nan,
                   ben_fig_dW2=np.nan, short_name=None, teff_published=np.nan)
        gaia = str(r.gaia_dr2).split(".")[0] if pd.notna(r.gaia_dr2) else ""
        if not gaia.isdigit() and str(r.id).startswith("g"):
            gaia = str(r.id)[1:]  # the id carries the exact DR2 id
        hit = by_gaia.get(gaia)
        if hit is not None:
            row["park_class"] = hit.park_class if pd.notna(hit.park_class) else None
            row["stetson_var"] = bool(hit.stetson_var) if hasattr(hit, "stetson_var") else False
            row["ben_fig_age"] = getattr(hit, "fig_age", np.nan)
            row["ben_fig_dW2"] = getattr(hit, "fig_dW2", np.nan)
        if r.group == "confirmed":
            system = str(r.id)[2:] if str(r.id).startswith("c_") else str(r.id)
            c = by_system.get(system)
            if c is not None:
                row["short_name"] = str(c.short_name) if pd.notna(c.get("short_name")) else system
                row["ben_fig_age"] = c.get("ben_fig_age_myr", np.nan)
                row["ben_fig_dW2"] = c.get("ben_fig_dW2", np.nan)
                # "3050 +/- 100", "~3000 (Table 4; ...)", "3356 (disked; ...)"
                m = re.search(r"([0-9]{3,5})", str(c.get("teff_K", "")))
                row["teff_published"] = float(m.group(1)) if m else np.nan
            else:
                row["short_name"] = system
        extra.append(row)
    sample = pd.concat([sample, pd.DataFrame(extra, index=sample.index)], axis=1)
    sample["ben_variable"] = sample.ben_fig_age.notna()
    if "teff" not in sample:
        sample["teff"] = np.nan
    sample["teff_used"] = sample.teff.fillna(sample.teff_published)
    return sample, ben, confirmed


def load_spherex(data):
    spx = pd.read_csv(data / "spherex.csv.gz",
                      dtype=dict(id=str, status=str, obsid=str, neigh_close=str, url=str))
    _require(spx, "det mjd obsid id wl status flux error neigh20_flux neigh_close".split(),
             "spherex.csv.gz")
    return spx


def load_wise(data):
    wise = pd.read_csv(data / "wise.csv.gz",
                       dtype=dict(id=str, survey=str, ph_qual=str, cc_flags=str))
    _require(wise, "id survey mjd sep w1mpro w1sigmpro w2mpro w2sigmpro "
                   "ph_qual cc_flags qual_frame".split(), "wise.csv.gz")
    if "qi_fact" not in wise:
        wise["qi_fact"] = np.nan
    return wise


def ok_exposures(spx):
    """Fitted exposures inside the bin grid, negative fluxes included."""
    ok = spx[(spx.status == "ok") & np.isfinite(spx.wl) & np.isfinite(spx.flux)].copy()
    ok = ok[(ok.wl >= BINS[0]) & (ok.wl < BINS[-1])]
    ok["bin"] = np.searchsorted(BINS, ok.wl.values, side="right") - 1
    return ok


def spectra_matrices(ok, ids):
    """Binned median flux, its error, the exposure scatter and the counts.

    One row per sample star, in sample order, so a star with no usable
    exposure keeps a row of NaNs instead of vanishing. The bin error is
    the root-mean-square fit error over root-n, as the exploratory code
    had it; the scatter column says what the exposures themselves did.
    """
    shape = (len(ids), len(CENT))
    flux = np.full(shape, np.nan); err = np.full(shape, np.nan)
    scatter = np.full(shape, np.nan); count = np.zeros(shape)
    if len(ok):
        g = ok.groupby(["id", "bin"]).agg(
            flux=("flux", "median"), n=("flux", "size"),
            err=("error", lambda x: np.sqrt(np.nanmean(np.asarray(x, float) ** 2)) / np.sqrt(len(x))),
            scatter=("flux", lambda x: np.std(x, ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan),
        ).reset_index()
        pos = {tid: i for i, tid in enumerate(ids)}
        for r in g.itertuples():
            if r.id in pos:
                i, b = pos[r.id], int(r.bin)
                flux[i, b], err[i, b], scatter[i, b], count[i, b] = r.flux, r.err, r.scatter, r.n
    return flux, err, scatter, count


def _match_distance(target, control):
    """Template distance, plus which rungs of the ladder it could use.

    BP-RP carries the weight and mass breaks ties, as pre-registered:
    |Delta BP-RP|/0.25 plus half of |Delta log mass|/0.25. A missing term
    drops out instead of taking a made-up value. Only a star with no
    BP-RP may use temperature, scaled so 0.025 dex counts like 0.25 mag
    of BP-RP, and a star with none of the three gets no template.
    """
    terms, used = [], []
    if np.isfinite(target["bp_rp"]) and np.isfinite(control["bp_rp"]):
        terms.append(abs(target["bp_rp"] - control["bp_rp"]) / 0.25); used.append("bp_rp")
    elif np.isfinite(target["teff_used"]) and np.isfinite(control["teff_used"]) \
            and target["teff_used"] > 0 and control["teff_used"] > 0:
        terms.append(abs(np.log10(target["teff_used"]) - np.log10(control["teff_used"])) / 0.025)
        used.append("teff")
    if np.isfinite(target["mass"]) and np.isfinite(control["mass"]) \
            and target["mass"] > 0 and control["mass"] > 0:
        terms.append(0.5 * abs(np.log10(target["mass"]) - np.log10(control["mass"])) / 0.25)
        used.append("mass")
    if not terms:
        return np.inf, "none"
    return float(sum(terms)), "+".join(used)


def template_shapes(sample, flux, hold_cluster=False):
    """Unscaled diskless template shape per star, with its provenance.

    Each shape is the median normalised spectrum of the 12 nearest
    diskless controls. A control never templates itself, and controls
    without a usable 0.95-1.60 um normalisation can't template anyone.
    Shapes stay unscaled here so the injections can refit the scale on a
    spectrum that now contains a rim, which is where a hot rim does its
    quiet damage.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        norm_scale = np.nanmedian(np.where(SCALE_BINS, flux, np.nan), axis=1)
    normalised = flux / norm_scale[:, None]
    controls = [i for i in range(len(sample))
                if sample.group.iloc[i] == "diskless"
                and np.isfinite(norm_scale[i]) and norm_scale[i] > 0]
    shapes = np.full_like(flux, np.nan)
    bin_counts = np.zeros_like(flux)
    infos = []
    cluster = sample.cluster.fillna("").to_numpy() if hold_cluster else None
    for i in range(len(sample)):
        target = sample.iloc[i]
        ranked = []
        for j in controls:
            if j == i or (hold_cluster and cluster[i] and cluster[i] == cluster[j]):
                continue
            d, used = _match_distance(target, sample.iloc[j])
            if np.isfinite(d):
                ranked.append((d, str(sample.id.iloc[j]), j, used))
        ranked.sort(key=lambda t: (t[0], t[1]))
        chosen = ranked[:N_TEMPLATE]
        if chosen:
            stack = normalised[[c[2] for c in chosen]]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                shapes[i] = np.nanmedian(stack, axis=0)
            bin_counts[i] = np.isfinite(stack).sum(axis=0)
        infos.append(dict(
            n_template=len(chosen),
            template_ids=";".join(c[1] for c in chosen),
            template_match=chosen[0][3] if chosen else "none",
            template_distance_max=float(chosen[-1][0]) if chosen else np.nan,
        ))
    return shapes, bin_counts, infos


def scale_template(flux_row, shape):
    """Scale a template shape to one spectrum on 0.95-1.60 um only."""
    m = SCALE_BINS & np.isfinite(flux_row) & np.isfinite(shape) & (shape > 0)
    if m.sum() < 3:
        return np.full_like(shape, np.nan), np.nan, np.nan, int(m.sum())
    ratio = flux_row[m] / shape[m]
    a = float(np.median(ratio))
    if not np.isfinite(a) or a <= 0:
        return np.full_like(shape, np.nan), np.nan, np.nan, int(m.sum())
    return a * shape, a, robust_sigma(ratio / a), int(m.sum())


def band_excess(flux, template, lo, hi):
    """Median excess over photosphere across the bins in [lo, hi]."""
    b = (CENT >= lo) & (CENT <= hi)
    ratio = np.where(np.isfinite(flux) & np.isfinite(template) & (template > 0),
                     flux / template - 1.0, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(ratio[:, b], axis=1) if ratio.ndim == 2 \
            else float(np.nanmedian(ratio[b]))


def pah_index(flux_row):
    """3.3 um residual against a linear 3.0-3.65 um continuum.

    The spectrum here is excess plus photosphere, which is just the
    observed spectrum. At 0.02 dex the feature is one bin, so this index
    can say whether something sits there, not what it looks like.
    """
    def med(lo, hi):
        b = (CENT >= lo) & (CENT <= hi) & np.isfinite(flux_row)
        return (float(np.median(flux_row[b])), float(np.median(CENT[b]))) if b.any() \
            else (np.nan, np.nan)
    f1, x1 = med(3.00, 3.15); f2, x2 = med(3.45, 3.65); f, x = med(3.22, 3.38)
    if not np.all(np.isfinite([f1, x1, f2, x2, f, x])) or x2 == x1:
        return np.nan
    continuum = f1 + (f2 - f1) * (x - x1) / (x2 - x1)
    return float(f / continuum - 1.0) if continuum > 0 else np.nan


def bb_nu(wavelength_um, temperature):
    """Blackbody F_nu shape, in arbitrary units."""
    lam = np.asarray(wavelength_um, float)
    return lam ** -3 / np.expm1(14387.77 / (lam * temperature))


def rim_fit(flux_row, template, err_row, bin_sigma):
    """Single-blackbody fit to the 1.6-5.0 um excess of one star.

    Each bin weighs by its fit error and the diskless template scatter in
    that bin, added in quadrature, so a bright star doesn't get a rim
    temperature decided by template mismatch alone. The chi-squared is
    still descriptive, because template errors move neighbouring bins
    together. Temperature comes off a grid with a non-negative amplitude
    solved at each step, and the interval is where chi-squared stays
    within one of the minimum.
    """
    b = (CENT >= 1.6) & (CENT <= 5.0) & np.isfinite(flux_row) \
        & np.isfinite(template) & (template > 0)
    if b.sum() < 8:
        return dict(rim_T=np.nan, rim_T_lo=np.nan, rim_T_hi=np.nan, rim_chi2=np.nan,
                    rim_dof=int(max(b.sum() - 2, 0)), rim_f46_model=np.nan,
                    rim_amp_uJy=np.nan, rim_n_bins=int(b.sum()))
    excess, lam, phot = flux_row[b] - template[b], CENT[b], template[b]
    sigma = np.sqrt(np.nan_to_num(err_row[b], nan=0.0) ** 2
                    + (np.nan_to_num(bin_sigma[b], nan=0.05) * phot) ** 2)
    sigma = np.where(sigma > 0, sigma, np.nanmedian(sigma[sigma > 0]) if (sigma > 0).any() else 1.0)
    chi2s, amps = [], []
    for temp in RIM_TEMPERATURES:
        model = bb_nu(lam, temp) / bb_nu(4.7, temp)
        w = 1.0 / sigma ** 2
        amp = max(0.0, float(np.sum(w * model * excess) / np.sum(w * model ** 2)))
        amps.append(amp)
        chi2s.append(float(np.sum(((excess - amp * model) / sigma) ** 2)))
    chi2s, amps = np.array(chi2s), np.array(amps)
    k = int(np.argmin(chi2s))
    inside = RIM_TEMPERATURES[chi2s <= chi2s[k] + 1.0]
    model_bands = (CENT >= 4.4) & (CENT <= 5.0) & np.isfinite(template) & (template > 0)
    f46_model = float(np.median(amps[k] * bb_nu(CENT[model_bands], RIM_TEMPERATURES[k])
                                / bb_nu(4.7, RIM_TEMPERATURES[k]) / template[model_bands])) \
        if model_bands.any() else np.nan
    return dict(rim_T=float(RIM_TEMPERATURES[k]), rim_T_lo=float(inside.min()),
                rim_T_hi=float(inside.max()), rim_chi2=float(chi2s[k]),
                rim_dof=int(b.sum() - 2), rim_f46_model=f46_model,
                rim_amp_uJy=float(amps[k]), rim_n_bins=int(b.sum()))


def _interp_finite(x, xp, fp):
    m = np.isfinite(fp)
    return np.interp(x, xp[m], fp[m]) if m.sum() >= 2 else np.full(len(np.atleast_1d(x)), np.nan)


def pair_medians(ok, template, ids):
    """Simultaneous dichroic-pair excess per star and pair.

    For each OBSID the long/short flux ratio is divided by the template
    ratio at those exact wavelengths, so the check never compares
    exposures taken at different times and doesn't care about the overall
    scale. Repeated rows for one detector in an OBSID collapse to their
    median first. Both fluxes have to be positive, since a ratio through
    zero says nothing.
    """
    out = {tid: {} for tid in ids}
    pos = {tid: i for i, tid in enumerate(ids)}
    rows = []
    if len(ok):
        usable = ok[ok.id.isin(pos) & (ok.flux > 0)]
        for (tid, obsid), s in usable.groupby(["id", "obsid"], sort=False):
            i = pos[tid]
            by_det = {}
            for det, g in s.groupby("det"):
                by_det[int(det)] = (float(g.wl.median()), float(g.flux.median()),
                                    float(g.mjd.median()))
            for short, long in PAIRS:
                if short not in by_det or long not in by_det:
                    continue
                (ws, fs, ms), (wl_, fl, ml) = by_det[short], by_det[long]
                templ = _interp_finite([ws, wl_], CENT, template[i])
                if not np.all(np.isfinite(templ)) or (templ <= 0).any():
                    continue
                rows.append(dict(id=tid, obsid=obsid, pair=f"D{short}/D{long}",
                                 mjd=(ms + ml) / 2, wl_short=ws, wl_long=wl_,
                                 excess=float((fl / fs) / (templ[1] / templ[0]) - 1.0)))
    pairs = pd.DataFrame(rows, columns=["id", "obsid", "pair", "mjd",
                                        "wl_short", "wl_long", "excess"])
    for tid in ids:
        for pair in ("D1/D4", "D2/D5", "D3/D6"):
            key = "pair_" + pair.replace("/", "")
            s = pairs[(pairs.id == tid) & (pairs.pair == pair)].excess if len(pairs) else []
            out[tid][key] = float(np.median(s)) if len(s) else np.nan
            out[tid][key + "_n"] = int(len(s))
            out[tid][key + "_sigma"] = robust_sigma(s)
    return out, pairs


def parse_neighbours(value):
    """neigh_close as [[separation arcsec, flux uJy], ...], however stored."""
    if isinstance(value, list):
        pairs = value
    elif value is None or (isinstance(value, float) and not np.isfinite(value)) \
            or str(value).strip() in ("", "nan", "[]"):
        return []
    else:
        try:
            pairs = ast.literal_eval(str(value))
        except (ValueError, SyntaxError):
            return []
    out = []
    for p in pairs or []:
        try:
            sep, flux = float(p[0]), float(p[1])
        except (TypeError, ValueError, IndexError):
            continue
        if np.isfinite(sep) and np.isfinite(flux):
            out.append((sep, flux))
    return out




def crowding(sample, ok, template, f35, f35_threshold):
    """Test C flags from the fitted neighbours in the SPHEREx table.

    The committed table carries everything this needs, so the Gaia scene
    in the archive cache isn't consulted: ``neigh_close`` lists neighbours
    to six pixels with nominal separations in arcsec, and
    ``neigh20_flux`` sums those inside about 20 arcsec. Ratios form per
    exposure and then take the median over usable exposures, which keeps
    one noisy stamp from exiling a star. The 3-5 um medians ride along
    because a red neighbour matters most exactly where the disk is.

    A deblended-away candidate has to pass all three pre-registered
    parts: AllWISE claimed a W3 or W4 excess, the deblended SPHEREx
    3.5 um excess sits inside the diskless range, and a close neighbour
    can supply the claimed WISE flux under the proxy defined at the top
    of this file. Confirmed systems carry the flags too, doubles
    included, but they were never in the headline to begin with.
    """
    by_id = {tid: g for tid, g in ok.groupby("id")} if len(ok) else {}
    records = {}
    for i, r in enumerate(sample.itertuples()):
        s = by_id.get(r.id)
        rec = dict(neigh6_ratio=np.nan, neigh20_ratio=np.nan, neigh6_ratio_long=np.nan,
                   neigh20_ratio_long=np.nan, neigh_nearest_arcsec=np.nan,
                   neigh12_flux35_uJy=np.nan, neigh18_flux35_uJy=np.nan,
                   alone_ratio35=np.nan, broad_ratio35=np.nan, n_crowding_exp=0,
                   severely_blended=False, deblended_away=False,
                   wise_W3_supply_ratio=np.nan, wise_W4_supply_ratio=np.nan,
                   wise_W3_excess_uJy=np.nan, wise_W4_excess_uJy=np.nan)
        if s is not None and len(s):
            rows = []
            for e in s.itertuples():
                if not np.isfinite(e.flux) or e.flux <= 0:
                    continue
                neigh = parse_neighbours(e.neigh_close)
                close = [f for sep, f in neigh if sep <= BLEND_CLOSE_ARCSEC]
                rows.append(dict(
                    wl=e.wl,
                    r6=max([0.0] + close) / e.flux,
                    r20=float(e.neigh20_flux) / e.flux if np.isfinite(e.neigh20_flux) else np.nan,
                    nearest=min([sep for sep, _ in neigh], default=np.nan),
                    f12=sum(max(f, 0.0) for sep, f in neigh if sep <= WISE_BANDS["W3"]["radius"]),
                    f18=sum(max(f, 0.0) for sep, f in neigh if sep <= WISE_BANDS["W4"]["radius"]),
                    alone=float(e.flux_alone) / e.flux if hasattr(e, "flux_alone")
                    and np.isfinite(e.flux_alone) else np.nan,
                    broad=float(e.flux_broad) / e.flux if hasattr(e, "flux_broad")
                    and np.isfinite(e.flux_broad) else np.nan,
                ))
            if rows:
                d = pd.DataFrame(rows)
                red = d[(d.wl >= 3.2) & (d.wl <= 3.8)]
                if len(red) < 3:
                    red = d[(d.wl >= 3.0) & (d.wl <= 5.0)]
                long = d[(d.wl >= 3.0) & (d.wl <= 5.0)]
                rec.update(
                    neigh6_ratio=float(d.r6.median()), neigh20_ratio=float(d.r20.median()),
                    neigh6_ratio_long=float(long.r6.median()) if len(long) else np.nan,
                    neigh20_ratio_long=float(long.r20.median()) if len(long) else np.nan,
                    neigh_nearest_arcsec=float(d.nearest.median()) if d.nearest.notna().any() else np.nan,
                    neigh12_flux35_uJy=float(red.f12.median()) if len(red) else np.nan,
                    neigh18_flux35_uJy=float(red.f18.median()) if len(red) else np.nan,
                    alone_ratio35=float(red.alone.median()) if len(red) else np.nan,
                    broad_ratio35=float(red.broad.median()) if len(red) else np.nan,
                    n_crowding_exp=len(d),
                )
                rec["severely_blended"] = bool(
                    (np.isfinite(rec["neigh6_ratio"]) and rec["neigh6_ratio"] > BLEND_CLOSE_FRACTION)
                    or (np.isfinite(rec["neigh20_ratio"]) and rec["neigh20_ratio"] > BLEND_WIDE_FRACTION))
        # Claimed WISE excess against what the neighbours could provide.
        # A blackbody at the star's temperature carries 3.5 um to W3/W4.
        # The measured 2.5-5 um slope can't do this job, because it's still
        # shallower than Rayleigh-Jeans and would invent photosphere.
        teff = _float(getattr(r, "teff_used", np.nan)) or 3500.0
        b35 = (CENT >= 3.2) & (CENT <= 3.8) & np.isfinite(template[i])
        template35 = float(np.median(template[i][b35])) if b35.any() else np.nan
        can_supply = False
        for band, mag_col, claimed in (("W3", "w3", bool(getattr(r, "exW3", False))),
                                       ("W4", "w4", bool(getattr(r, "exW4", False)))):
            mag = _float(getattr(r, mag_col, np.nan))
            neigh35 = rec["neigh12_flux35_uJy" if band == "W3" else "neigh18_flux35_uJy"]
            if mag is None or not np.isfinite(template35):
                continue
            info = WISE_BANDS[band]
            observed = info["zero_point_jy"] * 10 ** (-0.4 * mag) * 1e6  # uJy
            photosphere = template35 * bb_nu(info["wavelength"], teff) / bb_nu(3.5, teff)
            excess = observed - photosphere
            rec[f"wise_{band}_excess_uJy"] = float(excess)
            if excess > 0 and np.isfinite(neigh35):
                supply = neigh35 * bb_nu(info["wavelength"], teff) / bb_nu(3.5, teff)
                rec[f"wise_{band}_supply_ratio"] = float(supply / excess)
                if claimed and supply / excess >= WISE_SUPPLY_FRACTION:
                    can_supply = True
        rec["deblended_away"] = bool(
            (bool(getattr(r, "exW3", False)) or bool(getattr(r, "exW4", False)))
            and np.isfinite(f35[i]) and np.isfinite(f35_threshold)
            and f35[i] <= f35_threshold and can_supply)
        records[r.id] = rec
    return records


def assign_groups(results):
    """Headline and sensitivity membership for every star.

    The headline old sample is the figure-recovered stars with an exact
    or secure match, split at 25 Myr on the sample cluster age. Probable
    matches and reconstruction-only stars keep their own labels rather
    than slipping in or out quietly. Young Class II stars and the
    confirmed systems complete the picture, and the confirmed systems
    always stay separate. Severe blending or a deblended-away flag
    removes a young or old star from the headline; the star itself stays
    in every table with the reason attached.
    """
    groups, ages, reasons = [], [], []
    for r in results.itertuples():
        age = _float(r.age)
        age_bin = None
        if age is not None:
            age_bin = "young_lt10" if age < 10 else "10_25" if age <= 25 else "25plus"
        reason = ""
        if r.group == "diskless":
            g = "diskless"
        elif r.group == "confirmed":
            g = "confirmed"
        elif r.group == "young" and age is not None and age < 10:
            g = "young"
        elif r.group == "old" and r.figure_status in FIGURE_STATUSES \
                and age is not None and age >= 10:
            g = "old_10_25" if age <= 25 else "old_25plus"
        elif r.group == "old" and bool(r.in_recon):
            g, reason = "old_reconstruction", "not an exact/secure figure match"
        else:
            g, reason = "other", "outside the headline definitions"
        if g in HEADLINE_GROUPS:
            if bool(r.severely_blended):
                reason = "severely blended (Test C)"
            if bool(r.deblended_away):
                reason = (reason + "; " if reason else "") + "deblended-away candidate (Test C)"
            if not np.isfinite(r.f46) and not np.isfinite(r.f35):
                reason = (reason + "; " if reason else "") + "no usable SPHEREx excess"
        groups.append(g); ages.append(age_bin); reasons.append(reason)
    results["analysis_group"] = groups
    results["age_bin"] = ages
    results["exclusion_reason"] = reasons
    results["in_headline"] = [
        g in HEADLINE_GROUPS and not bool(s) and not bool(d)
        for g, s, d in zip(groups, results.severely_blended, results.deblended_away)]
    return results


def _tertiles(masses):
    """Mass-tertile labels, with missing masses in their own stratum."""
    masses = np.asarray(masses, float)
    finite = masses[np.isfinite(masses)]
    if len(finite) < 6:
        return np.zeros(len(masses), int), []
    edges = np.unique(np.percentile(finite, [100 / 3, 200 / 3]))
    labels = np.full(len(masses), len(edges) + 1, int)  # missing mass
    m = np.isfinite(masses)
    labels[m] = np.digitize(masses[m], edges, right=False)
    return labels, [float(e) for e in edges]


def permutation_test(a, b, mass_a=None, mass_b=None, n=20000, seed=SEED):
    """Two-sided Monte-Carlo permutation test on a difference of medians.

    When masses arrive, labels shuffle only inside mass tertiles of the
    combined sample, which is what stops a mass gradient from dressing
    itself as an age gradient. A stratum holding one group only can't
    shuffle, and the test says so through its stratum counts rather than
    pretending otherwise.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = float(np.median(a) - np.median(b)) if len(a) and len(b) else np.nan
    if len(a) < MIN_GROUP or len(b) < MIN_GROUP:
        return dict(effect=obs, p=None, n_permutations=0, mass_tertile_edges=[],
                    strata=[])
    values = np.r_[a, b]
    labels0 = np.r_[np.zeros(len(a), int), np.ones(len(b), int)]
    if mass_a is None:
        strata, edges = np.zeros(len(values), int), []
    else:
        strata, edges = _tertiles(np.r_[np.asarray(mass_a, float), np.asarray(mass_b, float)])
    rng = np.random.default_rng(seed)
    count = 0
    index_by_stratum = [np.where(strata == s)[0] for s in np.unique(strata)]
    for _ in range(n):
        labels = labels0.copy()
        for idx in index_by_stratum:
            labels[idx] = rng.permutation(labels[idx])
        if abs(np.median(values[labels == 0]) - np.median(values[labels == 1])) >= abs(obs):
            count += 1
    return dict(
        effect=obs, p=float((count + 1) / (n + 1)), n_permutations=n,
        mass_tertile_edges=edges,
        strata=[dict(stratum=int(s), n_a=int(((strata == s) & (labels0 == 0)).sum()),
                     n_b=int(((strata == s) & (labels0 == 1)).sum()))
                for s in np.unique(strata)],
    )


def compare(frame_a, frame_b, quantity, control_sigma, n_perm=20000,
            label_a="a", label_b="b", seed=SEED):
    """One median comparison, with every number the README might quote."""
    a = frame_a[np.isfinite(frame_a[quantity])]
    b = frame_b[np.isfinite(frame_b[quantity])]
    perm = permutation_test(a[quantity], b[quantity], a.mass, b.mass, n=n_perm, seed=seed)
    out = dict(
        quantity=quantity, group_a=label_a, group_b=label_b,
        n_a=len(a), n_b=len(b),
        median_a=float(a[quantity].median()) if len(a) else None,
        median_b=float(b[quantity].median()) if len(b) else None,
        effect_median_a_minus_b=perm["effect"],
        permutation_p_stratified=perm["p"],
        n_permutations=perm["n_permutations"],
        mass_tertile_edges=perm["mass_tertile_edges"], strata=perm["strata"],
        control_sigma=control_sigma,
        effect_over_control_sigma=float(abs(perm["effect"]) / control_sigma)
        if control_sigma and np.isfinite(control_sigma) and np.isfinite(perm["effect"]) else None,
        mannwhitney_U=None, mannwhitney_p=None,
        effect_bootstrap_q16=None, effect_bootstrap_q84=None,
        effect_bootstrap_q025=None, effect_bootstrap_q975=None,
        mass_median_a=float(a.mass.median()) if a.mass.notna().any() else None,
        mass_median_b=float(b.mass.median()) if b.mass.notna().any() else None,
    )
    if len(a) >= MIN_GROUP and len(b) >= MIN_GROUP:
        try:
            mw = stats.mannwhitneyu(a[quantity], b[quantity], alternative="two-sided")
            out["mannwhitney_U"], out["mannwhitney_p"] = float(mw.statistic), float(mw.pvalue)
        except ValueError:
            pass
        rng = np.random.default_rng(seed + 1)
        va, vb = a[quantity].values, b[quantity].values
        draws = [np.median(rng.choice(va, len(va), replace=True))
                 - np.median(rng.choice(vb, len(vb), replace=True)) for _ in range(5000)]
        q = np.percentile(draws, [2.5, 16, 84, 97.5])
        out.update(effect_bootstrap_q025=float(q[0]), effect_bootstrap_q16=float(q[1]),
                   effect_bootstrap_q84=float(q[2]), effect_bootstrap_q975=float(q[3]))
    return out


def _same_sign(x, y):
    return bool(x is not None and y is not None and np.isfinite(x) and np.isfinite(y)
                and x != 0 and y != 0 and np.sign(x) == np.sign(y))


def _survives(headline, check):
    effect = headline.get("effect_median_a_minus_b")
    other = check.get("effect_median_a_minus_b") if check else None
    return bool(_same_sign(effect, other)
                and check.get("n_a", 0) >= MIN_GROUP and check.get("n_b", 0) >= MIN_GROUP
                and abs(other) >= SENSITIVITY_EFFECT_FRACTION * abs(effect))


def tier_for(headline, pair_effect, mass_check, blend_check):
    """The pre-registered tier for one primary quantity.

    Established needs a stratified permutation p below 0.01, an effect
    past three control sigmas, a simultaneous-pair check with the same
    sign, and mass and blending sensitivities that both survive.
    Probable needs p below 0.05 with most checks agreeing in sign.
    Suggestive is a consistent direction that hasn't earned either, and
    anything the checks mostly contradict is Inconclusive. Direction
    here means the checks agree with the headline, not with a hoped-for
    sign, so an unexpected reversal can still be established.
    """
    effect, p = headline.get("effect_median_a_minus_b"), headline.get("permutation_p_stratified")
    ratio = headline.get("effect_over_control_sigma")
    checks = dict(
        pair_same_sign=_same_sign(effect, pair_effect),
        mass_same_sign=_same_sign(effect, (mass_check or {}).get("effect_median_a_minus_b")),
        blend_same_sign=_same_sign(effect, (blend_check or {}).get("effect_median_a_minus_b")),
        mass_survives=_survives(headline, mass_check),
        blend_survives=_survives(headline, blend_check),
        effect_over_3_control_sigma=bool(ratio is not None and ratio > 3.0),
    )
    agreeing = sum(checks[k] for k in ("pair_same_sign", "mass_same_sign", "blend_same_sign"))
    if effect is None or not np.isfinite(effect) or effect == 0 or p is None \
            or headline.get("n_a", 0) < MIN_GROUP or headline.get("n_b", 0) < MIN_GROUP:
        tier, why = "Inconclusive", "too few stars or no measurable effect"
    elif p < 0.01 and checks["effect_over_3_control_sigma"] and checks["pair_same_sign"] \
            and checks["mass_survives"] and checks["blend_survives"]:
        tier, why = "Established", "p<0.01, effect>3 control sigma, pair and sensitivities agree"
    elif p < 0.05 and agreeing >= 2:
        tier, why = "Probable", "p<0.05 and most checks agree in sign"
    elif agreeing >= 2:
        tier, why = "Suggestive", "direction consistent, but p>=0.05 or a check fails"
    else:
        tier, why = "Inconclusive", "the checks mostly contradict the headline direction"
    return dict(tier=tier, tier_reason=why, checks=checks, checks_agreeing=int(agreeing),
                pair_effect_median_a_minus_b=pair_effect)


TIER_ORDER = ("Inconclusive", "Suggestive", "Probable", "Established")


def _old_split(frame):
    return (frame[(frame.age >= 10) & (frame.age <= 25)],
            frame[frame.age > 25])


def comparison_samples(results):
    """The star sets behind the headline and each sensitivity check."""
    headline_old = results[results.in_headline
                           & results.analysis_group.isin(("old_10_25", "old_25plus"))]
    figure_old = results[results.analysis_group.isin(("old_10_25", "old_25plus"))]
    clean = ~results.severely_blended & ~results.deblended_away
    recon = results[(results.group == "old") & results.in_recon & clean]
    recon_only = results[(results.group == "old") & results.in_recon & clean
                         & ~results.figure_status.isin(FIGURE_STATUSES)]
    return dict(
        headline=_old_split(headline_old),
        mass_0p2_1p0=_old_split(headline_old[(headline_old.mass >= 0.2)
                                             & (headline_old.mass <= 1.0)]),
        include_blended=_old_split(figure_old),
        reconstruction=_old_split(recon),
        reconstruction_only=_old_split(recon_only),
    )


def injections(sample, ok, flux, err, shapes, template, results, bin_sigma,
               f46_threshold):
    """Inject blackbody rims into diskless exposures, one star at a time.

    One at a time matters here. Putting a rim into every control at once
    would put it into the templates too, and the pipeline would then
    congratulate itself for finding nothing. Each injection scales the
    rim so its median 4.4-5.0 um excess over that star's photosphere is
    the requested f46, adds it to the per-exposure fluxes, and reruns
    the binning, the 0.95-1.60 um scale fit, the band excesses and the
    rim fit against the untouched control template. A 1400 K rim reaches
    into the scaling window, so its recovered f46 should fall short, and
    that shortfall is a result rather than a bug.
    """
    by_id = {tid: g for tid, g in ok.groupby("id")} if len(ok) else {}
    controls = [i for i in range(len(sample)) if sample.group.iloc[i] == "diskless"
                and np.isfinite(template[i]).sum() >= 8]
    b46 = (CENT >= 4.4) & (CENT <= 5.0)
    out = []
    for temp in INJECTION_TEMPERATURES:
        for target in INJECTION_F46:
            recovered, temperatures, detected, deltas = [], [], [], []
            for i in controls:
                tid = sample.id.iloc[i]
                s = by_id.get(tid)
                if s is None or not np.isfinite(template[i][b46]).any():
                    continue
                unit = np.median(bb_nu(CENT[b46], temp) / template[i][b46])
                if not np.isfinite(unit) or unit <= 0:
                    continue
                amplitude = target / unit
                fake = s.copy()
                fake["flux"] = fake.flux.values + amplitude * bb_nu(fake.wl.values, temp)
                row, row_err, _, _ = spectra_matrices(fake, [tid])
                scaled, _, _, _ = scale_template(row[0], shapes[i])
                if not np.isfinite(scaled).any():
                    continue
                f46 = band_excess(row, scaled[None, :], *BANDS["f46"])[0]
                if not np.isfinite(f46):
                    continue
                recovered.append(f46)
                deltas.append(f46 - results.f46.iloc[i])
                hit = bool(np.isfinite(f46_threshold) and f46 > f46_threshold)
                detected.append(hit)
                if hit:
                    temperatures.append(rim_fit(row[0], scaled, row_err[0], bin_sigma)["rim_T"])
            recovered, deltas = np.array(recovered), np.array(deltas)
            temperatures = np.array([t for t in temperatures if np.isfinite(t)])
            out.append(dict(
                temperature_injected_K=temp, f46_injected=target,
                n_controls=len(recovered),
                detection_rate=float(np.mean(detected)) if detected else None,
                f46_recovered=summarize(recovered),
                f46_bias_median=float(np.median(recovered - target)) if len(recovered) else None,
                f46_delta_over_original=summarize(deltas),
                f46_delta_bias_median=float(np.median(deltas - target)) if len(deltas) else None,
                rim_T_recovered=summarize(temperatures),
                rim_T_bias_median_K=float(np.median(temperatures - temp)) if len(temperatures) else None,
            ))
    return out


def stack_pah(indices, flux, template, control_sigma, seed=SEED):
    """PAH index of a group stack, with bootstrap and control errors.

    Stars enter the stack as ratios to their own templates. Stacking the
    observed spectra instead would mix stellar shapes bin by bin, and the
    median can switch stars exactly where the feature sits; a diskless
    stack built that way doesn't come back at zero. The per-star index
    still uses the observed spectrum, as pre-registered. The bootstrap
    resamples stars, and the control error
    is the diskless PAH sigma over root-n for comparison.
    """
    rows = []
    for i in indices:
        if np.isfinite(flux[i]).sum() >= 8 and np.isfinite(template[i]).sum() >= 8:
            rows.append(np.where(template[i] > 0, flux[i] / template[i], np.nan))
    if len(rows) < MIN_GROUP:
        return dict(n=len(rows), pah_stack=None, pah_stack_bootstrap_sigma=None,
                    pah_stack_control_sigma=None)
    stack = np.array(rows)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        value = pah_index(np.nanmedian(stack, axis=0))
        rng = np.random.default_rng(seed)
        draws = [pah_index(np.nanmedian(stack[rng.integers(0, len(stack), len(stack))], axis=0))
                 for _ in range(1000)]
    draws = np.array([d for d in draws if np.isfinite(d)])
    return dict(
        n=len(rows), pah_stack=float(value) if np.isfinite(value) else None,
        pah_stack_bootstrap_sigma=float(np.std(draws, ddof=1)) if len(draws) > 1 else None,
        pah_stack_bootstrap_q16=float(np.percentile(draws, 16)) if len(draws) else None,
        pah_stack_bootstrap_q84=float(np.percentile(draws, 84)) if len(draws) else None,
        pah_stack_control_sigma=float(control_sigma / np.sqrt(len(rows)))
        if np.isfinite(control_sigma) else None,
    )


def _visits(mjd):
    """Visit labels for sorted times, split on gaps past 60 days."""
    mjd = np.asarray(mjd, float)
    return np.cumsum(np.r_[0, np.diff(mjd) > EPOCH_GAP_DAYS]) if len(mjd) else np.array([], int)


def _flag_ok(value, position, allowed):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return None
    s = str(value).strip()
    if len(s) <= position or s == "nan":
        return None
    return s[position] in allowed


def wise_epochs(wise):
    """Quality-cut WISE visit medians from the raw table, plus an audit.

    NEOWISE-R gets the pre-registered cuts: qual_frame at least 5,
    ph_qual A or B, and cc_flags 0, d or h. AllWISE never reported
    ph_qual or qual_frame, so those fields don't get invented here;
    AllWISE rows pass on separation, finite photometry and cc_flags
    alone, which is the honest version of what the exploratory script
    did by writing in "AA" and 10. Photometric quality is judged per
    band, so a ruined W1 doesn't throw away a good W2 from the same
    exposure. The 2.5-arcsec separation cut is the exploratory one, and
    the audit counts what each cut removed.
    """
    audit = dict(rows_raw=len(wise), by_survey={})
    rows = []
    for survey, whole in wise.groupby("survey"):
        d = whole[whole.sep <= WISE_SEPARATION_ARCSEC].copy()
        counts = dict(rows_raw=len(whole), rows_within_separation=len(d))
        if survey == "NEOWISE":
            d = d[d.qual_frame >= 5]
            counts["rows_qual_frame"] = len(d)
        audit["by_survey"][str(survey)] = counts
        for tid, s in d.groupby("id"):
            s = s.sort_values("mjd")
            if not len(s):
                continue
            for _, g in s.groupby(_visits(s.mjd.values)):
                rec = dict(id=tid, survey=str(survey), mjd=float(g.mjd.median()),
                           mjd_lo=float(g.mjd.min()), mjd_hi=float(g.mjd.max()),
                           n=len(g))
                keep = False
                for k, band in enumerate(("W1", "W2")):
                    mag, sig = f"w{k + 1}mpro", f"w{k + 1}sigmpro"
                    ok = []
                    for r in g.itertuples():
                        cc = _flag_ok(r.cc_flags, k, "0dh")
                        ph = _flag_ok(r.ph_qual, k, "AB")
                        ok.append(bool(np.isfinite(getattr(r, mag, np.nan))
                                       and cc is not False
                                       and (survey != "NEOWISE" or ph is True)))
                    gg = g[np.array(ok, bool)] if ok else g.iloc[0:0]
                    rec[band + "n"] = len(gg)
                    if len(gg) >= 3:
                        keep = True
                        rec[band] = float(gg[mag].median())
                        scatter = robust_sigma(gg[mag].values)
                        formal = float(np.nanmedian(gg[sig])) if gg[sig].notna().any() else np.nan
                        rec[band + "e"] = float(np.nanmax([
                            (scatter if np.isfinite(scatter) else 0.0) / np.sqrt(len(gg)),
                            (formal if np.isfinite(formal) else 0.0) / np.sqrt(len(gg)),
                            0.005]))
                    else:
                        rec[band], rec[band + "e"] = np.nan, np.nan
                if keep:
                    rows.append(rec)
    audit["epochs"] = len(rows)
    return pd.DataFrame(rows), audit


def load_rsr(data):
    curves = {}
    for band in ("W1", "W2"):
        path = data / f"RSR-{band}.EE.txt"
        if not path.exists():
            raise FileNotFoundError(
                f"{path} isn't committed yet; the WISE equal-energy response "
                "curves have to land in data/ by hand, since archive.py "
                "doesn't fetch them")
        d = np.loadtxt(path)
        curves[band] = (d[:, 0], d[:, 1])
    return curves


def _spectrum_at(wavelength, flux_row):
    """Binned spectrum at new wavelengths, extrapolated past the red end.

    About a sixth of the W2 response lies past the last SPHEREx bin, and
    a disk spectrum is rising exactly there, so truncation would bias
    disk stars in a way the diskless zero point can't repair. The red
    end instead follows a log-log slope from the last four positive
    bins, clipped to a sane range, anchored on the last measured bin.
    """
    wavelength = np.asarray(wavelength, float)
    m = np.isfinite(flux_row)
    if m.sum() < 4:
        return np.full(len(wavelength), np.nan)
    out = np.interp(wavelength, CENT[m], flux_row[m],
                    left=flux_row[m][0], right=flux_row[m][-1])
    red = np.where(m & (flux_row > 0))[0][-4:]
    edge = CENT[m][-1]
    if len(red) >= 3 and flux_row[m][-1] > 0:
        slope = float(np.clip(np.polyfit(np.log(CENT[red]), np.log(flux_row[red]), 1)[0],
                              -4.0, 2.0))
        past = wavelength > edge
        out[past] = flux_row[m][-1] * (wavelength[past] / edge) ** slope
    return out


def synthetic_band_flux(flux_row, curve):
    """Band flux density through an equal-energy response curve.

    An equal-energy curve weights F_lambda, and F_lambda goes as
    F_nu/lambda^2, so the 1/lambda^2 stays inside the integral rather
    than being waved away. The normalisation makes a flat F_nu come back
    unchanged; the remaining constant is exactly what the diskless zero
    point absorbs.
    """
    lam, response = curve
    m = response > 0.01 * response.max()
    spectrum = _spectrum_at(lam[m], flux_row)
    if not np.isfinite(spectrum).all():
        return np.nan
    weight = response[m] / lam[m] ** 2
    return float(np.trapezoid(spectrum * weight, lam[m]) / np.trapezoid(weight, lam[m]))


def spherex_epochs(sample, ok, flux, curves):
    """Synthetic SPHEREx W1/W2 per season, by differential scaling.

    A single season rarely covers a WISE band evenly, so the season
    doesn't get integrated directly. The star's median spectrum goes
    through the response curve once, and each season then scales that
    band flux by the median ratio of its exposures to the median
    spectrum at their own wavelengths -- 2.9-3.9 um for W1 and
    3.9-5.05 um for W2. Whatever a season didn't observe is assumed to
    have moved with what it did, which is the price of the cadence.
    """
    by_id = {tid: g for tid, g in ok.groupby("id")} if len(ok) else {}
    rows = []
    for i, tid in enumerate(sample.id):
        s = by_id.get(tid)
        if s is None or not len(s) or np.isfinite(flux[i]).sum() < 8:
            continue
        s = s.sort_values("mjd").copy()
        median_at = _interp_finite(s.wl.values, CENT, flux[i])
        s["ratio"] = np.where(median_at > 0, s.flux.values / median_at, np.nan)
        base = {band: synthetic_band_flux(flux[i], curves[band]) for band in ("W1", "W2")}
        for _, g in s.groupby(_visits(s.mjd.values)):
            rec = dict(id=tid, survey="SPHEREx", mjd=float(g.mjd.median()),
                       mjd_lo=float(g.mjd.min()), mjd_hi=float(g.mjd.max()), n=len(g))
            keep = False
            for band, lo, hi in (("W1", 2.9, 3.9), ("W2", 3.9, 5.05)):
                gg = g[(g.wl >= lo) & (g.wl <= hi) & np.isfinite(g.ratio)]
                rec[band + "n"] = len(gg)
                if len(gg) >= 5 and np.isfinite(base[band]) and base[band] > 0:
                    ratio = float(gg.ratio.median())
                    if ratio > 0:
                        keep = True
                        rec[band] = float(-2.5 * np.log10(
                            base[band] * ratio / 1e6 / WISE_BANDS[band]["zero_point_jy"]))
                        sigma = robust_sigma(gg.ratio.values)
                        sigma = sigma if np.isfinite(sigma) else float(gg.ratio.std(ddof=1))
                        rec[band + "e"] = float(max(1.086 * sigma / np.sqrt(len(gg)) / ratio,
                                                    0.005))
                        rec[band + "_season_ratio"] = ratio
                        continue
                rec[band], rec[band + "e"] = np.nan, np.nan
                rec[band + "_season_ratio"] = np.nan
            if keep:
                rows.append(rec)
    return pd.DataFrame(rows)


def calibrate_epochs(wise, spherex, results):
    """Diskless zero point and epoch scatter, then the outburst flags.

    The offset for a band is the median over diskless stars of their own
    median SPHEREx-minus-NEOWISE deviation, so a control with many
    seasons doesn't outvote the rest. The scatter is the robust sigma of
    individual control epochs after that offset, because an outburst is
    an epoch-level claim and should be judged against epoch-level noise.
    A SPHEREx epoch flags when it sits past three of those sigmas from
    the star's NEOWISE median and past 0.15 mag, as pre-registered.
    """
    columns = ["id", "survey", "mjd", "mjd_lo", "mjd_hi", "n", "W1", "W1e", "W1n",
                "W2", "W2e", "W2n", "W1_season_ratio", "W2_season_ratio"]
    for frame in (wise, spherex):
        for c in columns:
            if c not in frame:
                frame[c] = np.nan
    epochs = pd.concat([wise[columns], spherex[columns]], ignore_index=True) \
        if len(wise) or len(spherex) else pd.DataFrame(columns=columns)
    meta = results.set_index("id")
    epochs["W1_raw"], epochs["W2_raw"] = epochs.W1, epochs.W2
    neowise = {}
    for tid, g in epochs[epochs.survey == "NEOWISE"].groupby("id"):
        neowise[tid] = {band: float(g[band].median()) if g[band].notna().any() else np.nan
                        for band in ("W1", "W2")}
        neowise[tid]["n_epochs"] = len(g)
    calibration = {}
    control_ids = set(results[results.group == "diskless"].id)
    for band in ("W1", "W2"):
        per_star, per_epoch = [], []
        spx = epochs[(epochs.survey == "SPHEREx") & epochs.id.isin(control_ids)]
        for tid, g in spx.groupby("id"):
            base = neowise.get(tid, {}).get(band, np.nan)
            dev = g[band].values - base
            dev = dev[np.isfinite(dev)]
            if len(dev):
                per_star.append(float(np.median(dev))); per_epoch.extend(dev)
        offset = float(np.median(per_star)) if per_star else 0.0
        corrected = np.array(per_epoch) - offset
        scatter = robust_sigma(corrected)
        calibration[band] = dict(
            zero_point_offset_spherex_minus_neowise=offset if per_star else None,
            n_control_stars=len(per_star), n_control_epochs=len(per_epoch),
            control_epoch_scatter=scatter,
            control_epoch_std=float(np.std(corrected, ddof=1)) if len(corrected) > 1 else None,
            control_deviation_after_correction=summarize(corrected),
            flag_threshold_mag=float(max(OUTBURST_SIGMA * scatter, OUTBURST_MAG))
            if np.isfinite(scatter) else None,
        )
        m = epochs.survey == "SPHEREx"
        epochs.loc[m, band] = epochs.loc[m, band] - offset
    for band in ("W1", "W2"):
        epochs[f"dm_{band}_neowise"] = [
            r[band] - neowise.get(r.id, {}).get(band, np.nan)
            for _, r in epochs.iterrows()]
        threshold = calibration[band]["flag_threshold_mag"]
        epochs[f"flag_{band}"] = [
            bool(survey == "SPHEREx" and threshold is not None
                 and np.isfinite(dm) and abs(dm) > threshold)
            for survey, dm in zip(epochs.survey, epochs[f"dm_{band}_neowise"])]
    flags = []
    for r in epochs.itertuples():
        hits = [getattr(r, f"dm_{b}_neowise") for b in ("W1", "W2")
                if getattr(r, f"flag_{b}")]
        flags.append("" if not hits else
                     "outburst" if min(hits) < 0 and max(hits) <= 0 else
                     "fade" if min(hits) >= 0 else "mixed")
    epochs["flag"] = flags
    epochs["year"] = 2016.0 + (epochs.mjd - 57388.5) / 365.25
    for c in ("analysis_group", "in_headline", "ben_variable", "cluster", "age"):
        epochs[c] = epochs.id.map(meta[c]) if c in meta else np.nan
    order = {tid: i for i, tid in enumerate(results.id)}
    epochs = epochs.sort_values(by=["id", "mjd"], kind="stable",
                                key=lambda s: s.map(order) if s.name == "id" else s)
    return epochs.reset_index(drop=True), calibration, neowise


def group_summary(frame, flux, template, positions, pah_control_sigma, thresholds):
    """Everything the README might quote about one group of stars."""
    out = dict(
        n=len(frame),
        n_with_spherex=int((frame.n_exp_ok > 0).sum()) if len(frame) else 0,
        clusters=sorted(str(c) for c in frame.cluster.dropna().unique()),
        age_myr=summarize(frame.age.values if len(frame) else []),
        mass_msun=summarize(frame.mass.values if len(frame) else []),
        n_severely_blended=int(frame.severely_blended.sum()) if len(frame) else 0,
        n_deblended_away=int(frame.deblended_away.sum()) if len(frame) else 0,
        n_ben_variables=int(frame.ben_variable.sum()) if len(frame) else 0,
    )
    for q in ("f22", "f35", "f46", "pah", "pair_D1D4", "pair_D2D5", "pair_D3D6",
              "scale_scatter", "n_exp_ok"):
        out[q] = summarize(frame[q].values if len(frame) else [])
    detected = frame[frame.rim_detected] if len(frame) else frame
    out["rim"] = dict(
        n_detected=len(detected),
        detection_fraction=float(len(detected) / frame.f46.notna().sum())
        if len(frame) and frame.f46.notna().sum() else None,
        temperature_K=summarize(detected.rim_T.values if len(detected) else []),
        f46_upper3_undetected=summarize(
            frame.loc[~frame.rim_detected, "f46_upper3"].values if len(frame) else []),
    )
    for q in ("f35", "f46"):
        finite = frame[np.isfinite(frame[q])] if len(frame) else frame
        out[f"{q}_past_threshold"] = dict(
            n=int((finite[q] > thresholds[q]).sum()) if len(finite) else 0,
            fraction=float((finite[q] > thresholds[q]).mean()) if len(finite) else None)
    indices = [positions[tid] for tid in frame.id if tid in positions]
    out["pah_stack"] = stack_pah(indices, flux, template, pah_control_sigma)
    return out


def _star_record(r, fields):
    return {f: (r.get(f) if hasattr(r, "get") else getattr(r, f, None)) for f in fields}


def _correlation(frame, x, y):
    d = frame[np.isfinite(frame[x]) & np.isfinite(frame[y])]
    if len(d) < 5 or d[x].nunique() < 3:
        return dict(n=len(d), spearman_rho=None, spearman_p=None)
    rho, p = stats.spearmanr(d[x], d[y])
    return dict(n=len(d), spearman_rho=float(rho), spearman_p=float(p))


def measure(sample, spx):
    """Spectra, templates, excesses, rim fits, pairs and crowding."""
    ids = list(sample.id)
    ok = ok_exposures(spx)
    flux, err, scatter, count = spectra_matrices(ok, ids)
    shapes, template_counts, infos = template_shapes(sample, flux)
    template = np.full_like(flux, np.nan)
    scale = np.full(len(ids), np.nan)
    scale_scatter = np.full(len(ids), np.nan)
    scale_bins = np.zeros(len(ids), int)
    for i in range(len(ids)):
        template[i], scale[i], scale_scatter[i], scale_bins[i] = \
            scale_template(flux[i], shapes[i])
    excesses = {q: band_excess(flux, template, lo, hi) for q, (lo, hi) in BANDS.items()}
    pah = np.array([pah_index(flux[i]) for i in range(len(ids))])
    controls = (sample.group == "diskless").values

    # The controls set every empirical error floor from here on. Their
    # leave-one-out excesses should centre on zero; if they don't, the
    # evidence shows the offset instead of hiding it in a correction.
    control = {}
    thresholds = {}
    for q, values in list(excesses.items()) + [("pah", pah)]:
        control[q] = summarize(values[controls])
        median, sigma = control[q]["median"], control[q]["robust_sigma"]
        thresholds[q] = float(median + 3 * sigma) if median is not None \
            and sigma is not None and np.isfinite(sigma) else np.nan
        control[q]["threshold_median_plus_3sigma"] = thresholds[q]
        finite = values[controls][np.isfinite(values[controls])]
        control[q]["false_positive_rate"] = float((finite > thresholds[q]).mean()) \
            if len(finite) and np.isfinite(thresholds[q]) else None
        control[q]["n_false_positive"] = int((finite > thresholds[q]).sum()) if len(finite) else 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        ratio = np.where(template > 0, flux / template - 1.0, np.nan)
    bin_sigma = np.array([robust_sigma(ratio[controls, b]) for b in range(len(CENT))])
    bin_median = np.array([np.nanmedian(ratio[controls, b])
                           if np.isfinite(ratio[controls, b]).any() else np.nan
                           for b in range(len(CENT))])
    control["bins"] = [dict(wavelength_um=float(CENT[b]), n=int(np.isfinite(ratio[controls, b]).sum()),
                            median_excess=float(bin_median[b]) if np.isfinite(bin_median[b]) else None,
                            robust_sigma=float(bin_sigma[b]) if np.isfinite(bin_sigma[b]) else None)
                       for b in range(len(CENT))]

    pairs_by_id, pairs = pair_medians(ok, template, ids)
    crowd = crowding(sample, ok, template, excesses["f35"], thresholds["f35"])
    exposures = {tid: g for tid, g in spx.groupby("id")} if len(spx) else {}
    usable = {tid: g for tid, g in ok.groupby("id")} if len(ok) else {}
    rows = []
    for i, tid in enumerate(ids):
        f46 = excesses["f46"][i]
        detected = bool(np.isfinite(f46) and np.isfinite(thresholds["f46"])
                        and f46 > thresholds["f46"])
        # The fit runs either way, but a temperature is only quoted for a
        # detection. The rest get a 3-sigma upper limit on f46 from the
        # control scatter, which is the quantity the threshold judged.
        rim = rim_fit(flux[i], template[i], err[i], bin_sigma)
        if not detected:
            rim.update(rim_T=np.nan, rim_T_lo=np.nan, rim_T_hi=np.nan,
                       rim_f46_model=np.nan, rim_amp_uJy=np.nan)
        band_errors = {}
        for q, (lo, hi) in BANDS.items():
            b = (CENT >= lo) & (CENT <= hi) & np.isfinite(err[i]) \
                & np.isfinite(template[i]) & (template[i] > 0)
            band_errors[q + "_err_measurement"] = float(
                np.median(err[i][b] / template[i][b]) / np.sqrt(b.sum())) if b.any() else np.nan
            sigma = control[q]["robust_sigma"]
            band_errors[q + "_err_control"] = float(sigma) if sigma is not None else np.nan
        rec = dict(
            id=tid, f22=float(excesses["f22"][i]), f35=float(excesses["f35"][i]),
            f46=float(f46), pah=float(pah[i]),
            pah_err_control=float(control["pah"]["robust_sigma"])
            if control["pah"]["robust_sigma"] is not None else np.nan,
            rim_detected=detected,
            f46_upper3=float(f46 + 3 * control["f46"]["robust_sigma"])
            if np.isfinite(f46) and control["f46"]["robust_sigma"] is not None else np.nan,
            template_scale=float(scale[i]), scale_scatter=float(scale_scatter[i]),
            n_scale_bins=int(scale_bins[i]),
            n_exp_total=len(exposures.get(tid, [])), n_exp_ok=len(usable.get(tid, [])),
            n_bins=int(np.isfinite(flux[i]).sum()),
            wl_min=float(usable[tid].wl.min()) if tid in usable else np.nan,
            wl_max=float(usable[tid].wl.max()) if tid in usable else np.nan,
            mjd_min=float(usable[tid].mjd.min()) if tid in usable else np.nan,
            mjd_max=float(usable[tid].mjd.max()) if tid in usable else np.nan,
            n_obsid=int(usable[tid].obsid.nunique()) if tid in usable else 0,
        )
        rec.update(band_errors); rec.update(rim); rec.update(infos[i])
        rec.update(pairs_by_id[tid]); rec.update(crowd[tid])
        rows.append(rec)
    measured = pd.DataFrame(rows).set_index("id").loc[ids].reset_index()
    results = pd.concat([sample.reset_index(drop=True),
                         measured.drop(columns=["id"])], axis=1)
    state = dict(ok=ok, flux=flux, err=err, scatter=scatter, count=count,
                 shapes=shapes, template=template, template_counts=template_counts,
                 scale=scale, control=control, thresholds=thresholds,
                 bin_sigma=bin_sigma, pairs=pairs)
    return assign_groups(results), state


def add_epoch_summaries(results, epochs, neowise):
    """Per-star Test B columns, so results.csv stands on its own."""
    rows = {}
    for tid in results.id:
        e = epochs[epochs.id == tid] if len(epochs) else epochs
        neo, spx = e[e.survey == "NEOWISE"], e[e.survey == "SPHEREx"]
        rec = dict(
            n_wise_epochs=int((e.survey != "SPHEREx").sum()) if len(e) else 0,
            n_neowise_epochs=len(neo), n_allwise_epochs=int((e.survey == "AllWISE").sum()),
            n_spherex_epochs=len(spx),
            neowise_median_W1=neowise.get(tid, {}).get("W1", np.nan),
            neowise_median_W2=neowise.get(tid, {}).get("W2", np.nan),
            neowise_W2_epoch_sigma=robust_sigma(neo.W2.values) if len(neo) else np.nan,
            neowise_W2_range=float(neo.W2.max() - neo.W2.min())
            if len(neo) and neo.W2.notna().sum() > 1 else np.nan,
            spherex_flag=";".join(sorted(set(spx.flag) - {""})) if len(spx) else "",
            n_flagged_epochs=int((spx.flag != "").sum()) if len(spx) else 0,
        )
        for band in ("W1", "W2"):
            dm = spx[f"dm_{band}_neowise"].values if len(spx) else np.array([])
            dm = dm[np.isfinite(dm)]
            rec[f"spherex_dm_{band}_median"] = float(np.median(dm)) if len(dm) else np.nan
            rec[f"spherex_dm_{band}_brightest"] = float(dm.min()) if len(dm) else np.nan
            rec[f"spherex_dm_{band}_faintest"] = float(dm.max()) if len(dm) else np.nan
        rows[tid] = rec
    extra = pd.DataFrame(rows).T.reindex(results.id)
    for c in extra.columns:
        results[c] = (extra[c].values if c == "spherex_flag"
                      else pd.to_numeric(extra[c], errors="coerce").values)
    for c in ("n_wise_epochs", "n_neowise_epochs", "n_allwise_epochs",
              "n_spherex_epochs", "n_flagged_epochs"):
        results[c] = results[c].fillna(0).astype(int)
    results["spherex_flag"] = results.spherex_flag.fillna("")
    return results


def definitions():
    return dict(
        bins="0.02 dex from 0.74 um; per-star bin is the median of ok exposures, "
             "negative fluxes included",
        template="median normalised spectrum of the 12 nearest diskless controls in "
                 "BP-RP (primary) and mass, leave-one-out; temperature replaces a "
                 "missing BP-RP, and template_match records the rung used",
        scale_window_um=[0.95, 1.60],
        bands_um={k: list(v) for k, v in BANDS.items()},
        control_scatter="1.4826*MAD sigma of leave-one-out diskless excesses",
        detection_threshold="control median + 3 control sigma",
        rim="weighted single-blackbody fit to the 1.6-5.0 um excess when f46 passes "
            "the threshold; otherwise f46_upper3 and no temperature",
        pah="3.22-3.38 um residual against a linear continuum from 3.00-3.15 and "
            "3.45-3.65 um in the observed spectrum; group stacks use ratios "
            "to each star template, since mixing stellar shapes bin by bin "
            "doesn't return zero for the controls",
        headline="young <10 Myr; old exact/secure figure matches at 10-25 and >25 Myr; "
                 "confirmed separate; severely blended and deblended-away excluded",
        permutation="two-sided Monte-Carlo test on the difference of medians, labels "
                    "shuffled inside mass tertiles of the combined sample",
        pair_check="simultaneous OBSID dichroic long/short ratio over the template ratio; "
                   "D1/D4 checks f35 and D3/D6 checks f46",
        sensitivity_survives=f"same sign as the headline and at least "
                             f"{SENSITIVITY_EFFECT_FRACTION} of its effect, with at "
                             f"least {MIN_GROUP} stars per side",
        severely_blended=f"median fitted neighbour within {BLEND_CLOSE_ARCSEC} arcsec past "
                         f"{BLEND_CLOSE_FRACTION} of the target, or neighbours within "
                         f"20 arcsec past {BLEND_WIDE_FRACTION}",
        deblended_away=f"AllWISE W3/W4 excess claimed, SPHEREx f35 inside the diskless "
                       f"threshold, and neighbours inside the WISE beam supplying at "
                       f"least {WISE_SUPPLY_FRACTION} of the claimed excess under the "
                       f"blackbody at the target temperature",
        wise_epochs="visits split on >60 day gaps; NEOWISE qual_frame>=5, ph_qual A/B, "
                    "cc_flags 0/d/h per band; AllWISE has no ph_qual or qual_frame, so "
                    "it passes on separation, finite photometry and cc_flags",
        spherex_epochs="seasons split on >60 day gaps; median spectrum through the "
                       "equal-energy response, each season scaled differentially by "
                       "its exposures in 2.9-3.9 (W1) or 3.9-5.05 um (W2), red end "
                       "extrapolated on the measured slope",
        outburst_flag=f"SPHEREx epoch past {OUTBURST_SIGMA} control epoch sigmas and "
                      f"{OUTBURST_MAG} mag from the star NEOWISE median",
        ben_variable="figure age and Delta-W2 present (ben_matches fig_age, confirmed "
                     "ben_fig_age_myr); park_class and stetson_var carried for audit",
        tiers="Established p<0.01, effect>3 control sigma, pair agrees, mass and "
              "blending survive; Probable p<0.05 with most checks agreeing; "
              "Suggestive for a consistent direction; Inconclusive otherwise",
    )


def test_a_evidence(results, state, n_perm=20000):
    """Group summaries and Test A, with tiers computed and not typed."""
    flux, template = state["flux"], state["template"]
    positions = {tid: i for i, tid in enumerate(results.id)}
    pah_sigma = state["control"]["pah"]["robust_sigma"] or np.nan
    samples = comparison_samples(results)
    headline = results[results.in_headline]

    groups = {}
    for name in HEADLINE_GROUPS:
        groups[name] = group_summary(headline[headline.analysis_group == name], flux, template,
                                     positions, pah_sigma, state["thresholds"])
        groups[name]["n_before_exclusions"] = int((results.analysis_group == name).sum())
    for name in ("confirmed", "diskless", "old_reconstruction"):
        groups[name] = group_summary(results[results.analysis_group == name], flux, template,
                                     positions, pah_sigma, state["thresholds"])

    # Test A. The primary quantity gets its tier from the pair check and
    # the mass and blending sensitivities; the reconstruction samples are
    # reported beside it without quietly joining the tier rule.
    test_a = dict(primary={}, sensitivities={}, secondary={})
    for name, (a, b) in samples.items():
        if name == "headline":
            continue
        test_a["sensitivities"][name] = {
            q: compare(a, b, q, state["control"][q]["robust_sigma"], n_perm=n_perm,
                       label_a="old_10_25", label_b="old_25plus", seed=SEED + 11)
            for q in ("f35", "f46", "f22")}
    mid, old = samples["headline"]
    for q in ("f35", "f46"):
        head = compare(mid, old, q, state["control"][q]["robust_sigma"], n_perm=n_perm,
                       label_a="old_10_25", label_b="old_25plus")
        pair_q = "pair_" + PAIR_FOR[q].replace("/", "")
        pair = compare(mid, old, pair_q, robust_sigma(
            results.loc[results.group == "diskless", pair_q].values),
            n_perm=n_perm, label_a="old_10_25", label_b="old_25plus", seed=SEED + 23)
        head.update(tier_for(head, pair["effect_median_a_minus_b"],
                             test_a["sensitivities"]["mass_0p2_1p0"][q],
                             test_a["sensitivities"]["include_blended"][q]))
        head["pair_check"] = dict(pair=PAIR_FOR[q], **pair)
        test_a["primary"][q] = head
    test_a["f22"] = compare(mid, old, "f22", state["control"]["f22"]["robust_sigma"],
                            n_perm=n_perm, label_a="old_10_25", label_b="old_25plus",
                            seed=SEED + 37)
    test_a["pah"] = compare(mid, old, "pah", pah_sigma, n_perm=n_perm,
                            label_a="old_10_25", label_b="old_25plus", seed=SEED + 41)
    test_a["tier_conservative"] = min(
        (test_a["primary"][q]["tier"] for q in ("f35", "f46")), key=TIER_ORDER.index)
    test_a["tier_note"] = ("the conservative tier is the weaker of f35 and f46; "
                           "each quantity also carries its own")
    young = headline[headline.analysis_group == "young"]
    for label, other in (("young_vs_old_10_25", mid), ("young_vs_old_25plus", old)):
        test_a["secondary"][label] = {
            q: compare(young, other, q, state["control"][q]["robust_sigma"],
                       n_perm=n_perm, label_a="young",
                       label_b=label.replace("young_vs_", ""), seed=SEED + 53)
            for q in ("f22", "f35", "f46", "pah")}
    figure_old = pd.concat([mid, old])
    test_a["correlations"] = dict(
        headline_old_f46_age=_correlation(figure_old, "age", "f46"),
        headline_old_f35_age=_correlation(figure_old, "age", "f35"),
        headline_old_f46_mass=_correlation(figure_old, "mass", "f46"),
        headline_all_f46_age=_correlation(headline, "age", "f46"),
    )
    test_a["pair_medians_by_group"] = {
        name: {p: summarize(results.loc[
            (results.analysis_group == name)
            & (results.in_headline if name in HEADLINE_GROUPS else True), p].values)
            for p in ("pair_D1D4", "pair_D2D5", "pair_D3D6")}
        for name in (*HEADLINE_GROUPS, "confirmed", "diskless")}
    test_a["clusters"] = []
    for (cluster, age), g in results.groupby(["cluster", "age"], dropna=True):
        h = g[g.in_headline]
        if len(h):
            test_a["clusters"].append(dict(
                cluster=str(cluster), age_myr=float(age), n_headline=len(h),
                n_diskless=int((g.group == "diskless").sum()),
                f35_median=float(h.f35.median()) if h.f35.notna().any() else None,
                f46_median=float(h.f46.median()) if h.f46.notna().any() else None,
                mass_median=float(h.mass.median()) if h.mass.notna().any() else None))
    test_a["clusters"].sort(key=lambda r: (r["age_myr"], r["cluster"]))
    return groups, test_a


STAR_FIELDS = ("id short_name group analysis_group in_headline cluster age mass bp_rp "
               "figure_status ben_variable f22 f35 f46 pah rim_detected rim_T rim_T_lo "
               "rim_T_hi f46_upper3 pair_D1D4 pair_D2D5 pair_D3D6 severely_blended "
               "deblended_away n_exp_ok").split()


def test_b_evidence(results, epochs, calibration, wise_audit):
    flagged = epochs[epochs.flag != ""] if len(epochs) else epochs
    spx = epochs[epochs.survey == "SPHEREx"] if len(epochs) else epochs

    def subset(frame):
        ids = set(frame.id)
        e = spx[spx.id.isin(ids)] if len(spx) else spx
        f = flagged[flagged.id.isin(ids)] if len(flagged) else flagged
        return dict(
            n_stars=len(frame), n_with_spherex_epochs=int(e.id.nunique()) if len(e) else 0,
            n_flagged_stars=int(f.id.nunique()) if len(f) else 0,
            n_flagged_epochs=len(f),
            flagged_star_ids=sorted(f.id.unique()) if len(f) else [],
            spherex_dm_W2=summarize(e.dm_W2_neowise.values if len(e) else []),
            spherex_dm_W1=summarize(e.dm_W1_neowise.values if len(e) else []),
            neowise_W2_epoch_sigma=summarize(frame.neowise_W2_epoch_sigma.values if len(frame) else []),
        )

    disk = results[results.group != "diskless"]
    out = dict(
        wise_audit=wise_audit,
        epochs_by_survey={str(k): int(v) for k, v in epochs.survey.value_counts().items()}
        if len(epochs) else {},
        year_range=[float(epochs.year.min()), float(epochs.year.max())] if len(epochs) else None,
        calibration=calibration,
        ben_variables=subset(results[results.ben_variable]),
        steady_disk_stars=subset(disk[~disk.ben_variable]),
        diskless=subset(results[results.group == "diskless"]),
        by_group={name: subset(results[results.analysis_group == name])
                  for name in (*HEADLINE_GROUPS, "confirmed", "diskless")},
        flagged_epochs=[
            dict(id=r.id, mjd=float(r.mjd), year=float(r.year), flag=r.flag,
                 analysis_group=r.analysis_group, ben_variable=bool(r.ben_variable),
                 W1=_float(r.W1), W2=_float(r.W2),
                 dm_W1_neowise=_float(r.dm_W1_neowise),
                 dm_W2_neowise=_float(r.dm_W2_neowise), n=int(r.n))
            for r in flagged.itertuples()],
    )
    j0808 = results[(results.id == "c_J0808") | (results.short_name == "J0808")]
    out["J0808"] = None
    if len(j0808):
        r = j0808.iloc[0]
        out["J0808"] = dict(
            **_star_record(r, STAR_FIELDS),
            n_wise_epochs=int(r.n_wise_epochs), n_spherex_epochs=int(r.n_spherex_epochs),
            spherex_flag=r.spherex_flag,
            epochs=[dict(survey=e.survey, mjd=float(e.mjd), year=float(e.year),
                         W1=_float(e.W1), W1e=_float(e.W1e), W2=_float(e.W2),
                         W2e=_float(e.W2e), dm_W2_neowise=_float(e.dm_W2_neowise),
                         flag=e.flag)
                    for e in epochs[epochs.id == r.id].itertuples()],
        )
    out["ben_variable_stars"] = [
        dict(**_star_record(r, STAR_FIELDS), park_class=r.park_class,
             stetson_var=bool(r.stetson_var), ben_fig_dW2=_float(r.ben_fig_dW2),
             spherex_flag=r.spherex_flag, n_flagged_epochs=int(r.n_flagged_epochs),
             spherex_dm_W2_median=_float(r.spherex_dm_W2_median),
             spherex_dm_W2_brightest=_float(r.spherex_dm_W2_brightest),
             spherex_dm_W2_faintest=_float(r.spherex_dm_W2_faintest))
        for _, r in results[results.ben_variable].iterrows()]
    return out


def test_c_evidence(results):
    fields = STAR_FIELDS + ("neigh6_ratio neigh20_ratio neigh6_ratio_long "
                            "neigh20_ratio_long neigh_nearest_arcsec exW3 exW4 "
                            "wise_W3_supply_ratio wise_W4_supply_ratio "
                            "wise_W3_excess_uJy wise_W4_excess_uJy alone_ratio35 "
                            "exclusion_reason").split()
    severe, deblended = results[results.severely_blended], results[results.deblended_away]
    return dict(
        n_severely_blended=len(severe), n_deblended_away=len(deblended),
        n_both=int((results.severely_blended & results.deblended_away).sum()),
        by_group={str(k): dict(n=int((results.analysis_group == k).sum()),
                               severely_blended=int((severe.analysis_group == k).sum()),
                               deblended_away=int((deblended.analysis_group == k).sum()))
                  for k in sorted(results.analysis_group.unique())},
        severely_blended=[_star_record(r, fields) for _, r in severe.iterrows()],
        deblended_away=[_star_record(r, fields) for _, r in deblended.iterrows()],
        crowding_all=dict(neigh6_ratio=summarize(results.neigh6_ratio.values),
                          neigh20_ratio=summarize(results.neigh20_ratio.values)),
    )


def spectra_table(results, state):
    """Long binned spectra with templates, the figure's only spectral input."""
    rows = []
    for i, r in enumerate(results.itertuples()):
        for b in range(len(CENT)):
            flux, template = state["flux"][i, b], state["template"][i, b]
            rows.append(dict(
                id=r.id, analysis_group=r.analysis_group, in_headline=bool(r.in_headline),
                bin=b, wl_lo=float(BINS[b]), wl=float(CENT[b]), wl_hi=float(BINS[b + 1]),
                flux_uJy=float(flux), error_uJy=float(state["err"][i, b]),
                scatter_uJy=float(state["scatter"][i, b]),
                n_exp=int(state["count"][i, b]), template_uJy=float(template),
                n_template_controls=int(state["template_counts"][i, b]),
                ratio=float(flux / template) if template > 0 and np.isfinite(flux) else np.nan,
                excess_uJy=float(flux - template)
                if np.isfinite(flux) and np.isfinite(template) else np.nan,
            ))
    return pd.DataFrame(rows)


def cluster_contrast(frame, key):
    """Exact two-sided sensitivity with one median per cluster.

    This changes the estimand and omits mass stratification. The resulting
    reference distribution assumes exchangeable cluster age labels.
    """
    from itertools import combinations
    tab = frame.groupby("cluster").agg(age=("age", "median"), y=(key, "median"))
    if frame.groupby("cluster").age.nunique().max() != 1:
        raise ValueError("Inconsistent cluster ages")
    x, young = tab.y.to_numpy(), tab.age.to_numpy() <= 25
    if not np.isfinite(x).all() or not 0 < young.sum() < len(x):
        raise ValueError("Cluster contrast needs two complete groups")
    observed = np.median(x[young]) - np.median(x[~young])
    perm = np.asarray(list(combinations(range(len(x)), young.sum())))
    mask = np.ones((len(perm), len(x)), bool)
    mask[np.arange(len(perm))[:, None], perm] = False
    rival = np.median(x[perm], axis=1) - np.median(x[np.where(mask)[1]].reshape(len(perm), -1), axis=1)
    hits = int(np.sum(abs(rival) >= abs(observed)-1.e-12))
    return dict(clusters=[int(young.sum()), int((~young).sum())], difference=observed,
                extreme=hits, total=len(perm), p=hits/len(perm))


def paired_control(stars, controls):
    """Keep the assigned pair intact, including when omitting a cluster."""
    from scipy.stats import binomtest
    z = stars.merge(controls, left_on="id", right_on="matched_to",
                    validate="one_to_one", suffixes=("", "_control"))
    if (z.cluster != z.cluster_control).any():
        raise ValueError("Paired controls must belong to the same cluster")
    diff = z.f46 - z.f46_control
    shared = sum(c in tpl.split(";") for c, tpl in zip(z.id_control, z.template_ids))
    only = (z.rim_detected & ~z.rim_detected_control).sum()
    reverse = (~z.rim_detected & z.rim_detected_control).sum()
    jk = np.array([diff[z.cluster != c].median() for c in z.cluster.unique()])
    return dict(n=len(z), clusters=len(jk), original_shared_templates=shared,
                candidate_only=int(only), control_only=int(reverse),
                discordant_p=binomtest(only, only+reverse).pvalue if only+reverse else 1.,
                median_difference=diff.median(),
                delete_cluster_sigma=np.std(jk) * np.sqrt(len(jk)-1) if len(jk)>1 else None,
                delta_mass_max=(z.mass-z.mass_control).abs().max())


def transfer_templates(results, flux):
    """Exclude the entire target cluster from its reference spectrum."""
    shape, _, _ = template_shapes(results, flux, hold_cluster=True)
    model = np.array([scale_template(f, s)[0] for f, s in zip(flux, shape)])
    other = results.copy()
    other["f46"] = band_excess(flux, model, *BANDS["f46"])
    control = other.group == "diskless"
    ref = other.loc[control, "f46"].to_numpy()
    threshold = np.nanmedian(ref) + 3 * robust_sigma(ref)
    if not np.isfinite(other.loc[control | other.group.eq("old"), "f46"]).all():
        raise ValueError("Missing cross-cluster reference")
    other["rim_detected"] = other.f46 > threshold
    cohort = other[other.analysis_group == "old_25plus"]
    pairs = paired_control(cohort[~cohort.severely_blended],
                           other[control & ~other.severely_blended])
    return dict(control_threshold=threshold, old_max=cohort.f46.max(),
                old_median=cohort.f46.median(), detections=int(cohort.rim_detected.sum()),
                brightest_ids=cohort.loc[cohort.f46 >= .5, "id"].tolist(),
                n_above_half=int((cohort.f46 >= .5).sum()), pairs=pairs)


def selection_review(results, data, flux):
    """Retrospective selection, matched controls and WISE fit-quality stress tests."""
    from scipy.stats import fisher_exact
    old = results[results.analysis_group.isin(["old_10_25", "old_25plus"])].copy()
    clean = old[~old.severely_blended]
    controls = results[(results.group == "diskless") & ~results.severely_blended]

    def split(d):
        return d[d.age <= 25], d[d.age > 25]

    def counts(d):
        return dict(n=len(d), detections=int(d.rim_detected.sum()), median=d.f46.median())

    def summary(d):
        a, b = split(d)
        table = [[g.rim_detected.sum(), (~g.rim_detected).sum()] for g in (a, b)]
        return dict(bins=[counts(a), counts(b)], delta_f46=a.f46.median()-b.f46.median(),
                    fisher_p=float(fisher_exact(table).pvalue))

    def long_only(d):
        return d[(d.exW3 | d.exW4) & ~d.CII]

    # WISE profile quality is a separate catalogue check, independent of the
    # SPHEREx fit. It still uses the WISE observations that selected the stars.
    catalog = pd.read_csv(data / "allwise-quality.csv", dtype=dict(cc_flags=str, id=str))
    if set(catalog.id) != set(old.id):
        raise ValueError("Incomplete AllWISE crossmatch")
    q = old.merge(catalog, on="id", suffixes=("", "_wise"), validate="one_to_many")
    q["sep"] = 3600 * np.hypot((q.ra-q.ra_wise)*np.cos(np.deg2rad(q.dec)), q.dec-q.dec_wise)
    q = q.sort_values(["sep", "designation"]).drop_duplicates("id")
    if q.sep.max() >= 1 or q.designation.duplicated().any():
        raise ValueError("Ambiguous or distant AllWISE counterpart")
    good = {}
    for k in (3, 4):
        good[k] = (q.ph_qual.str[k-1].isin(["A", "B"]) & q.cc_flags_wise.str[k-1].eq("0")
                   & q[f"w{k}rchi2"].between(0, 2, inclusive="left") & q.ext_flg.eq(0))
    both = q[~q.severely_blended & good[3] & good[4]]
    either = q[~q.severely_blended & ((good[3] & q.exW3) | (good[4] & q.exW4))]
    single = results[(results.group == "confirmed") & ~results.id.isin(["c_J0446", "c_J0949"])]
    return dict(
        hold_cluster=transfer_templates(results, flux),
        max_f46_over25=old[old.age > 25].f46.max(), confirmed_without_doubles=counts(single),
        class_ii=[counts(d[d.CII]) for d in split(old)],
        clean_young_cii=int((results.in_headline & (results.group=="young") & results.CII).sum()),
        clean_control_by_age=[counts(d) for d in split(controls)],
        ic348=counts(controls[controls.cluster=="IC_348"]),
        pairs=[paired_control(d, controls) for d in split(clean)],
        all_long_only=summary(long_only(old)), clean_long_only=summary(long_only(clean)),
        cluster={name: {key: cluster_contrast(d, key) for key in ("f46", "f35")}
                 for name, d in [("clean", clean), ("long_only", long_only(clean))]},
        wise=dict(max_sep=q.sep.max(), clean_both=summary(both), clean_any_excess=summary(either),
                  poor_profile=[[int((d[f"w{k}rchi2"] >= 2).sum()) for k in (3, 4)]
                                for d in split(q[~q.severely_blended])]))


def main(data_dir=None, n_perm=20000):
    """Run the full analysis and write the four output tables."""
    data = Path(data_dir) if data_dir is not None else HERE / "data"
    curves = load_rsr(data)
    sample, ben, _ = load_sample(data)
    spx, wise_raw = load_spherex(data), load_wise(data)
    results, state = measure(sample, spx)
    wise, wise_audit = wise_epochs(wise_raw)
    spherex = spherex_epochs(sample, state["ok"], state["flux"], curves)
    epochs, calibration, neowise = calibrate_epochs(wise, spherex, results)
    results = add_epoch_summaries(results, epochs, neowise)
    groups, test_a = test_a_evidence(results, state, n_perm=n_perm)
    injected = injections(sample, state["ok"], state["flux"], state["err"],
                          state["shapes"], state["template"], results,
                          state["bin_sigma"], state["thresholds"]["f46"])

    evidence = dict(
        retrospective=selection_review(results, data, state["flux"]),
        definitions=definitions(),
        inputs=dict(
            n_sample=len(sample), n_spherex_rows=len(spx),
            n_spherex_ok=len(state["ok"]),
            spherex_status={str(k).split(":")[0]: int(v) for k, v in
                            spx.status.str.split(":").str[0].value_counts().items()},
            spherex_mjd_range=[float(state["ok"].mjd.min()), float(state["ok"].mjd.max())]
            if len(state["ok"]) else None,
            n_wise_rows_raw=len(wise_raw), n_ben_matches=len(ben),
            ben_figure_status={str(k): int(v) for k, v in
                               ben.status.value_counts().items()} if "status" in ben else {},
            n_permutations=n_perm, seed=SEED,
        ),
        sample=dict(
            by_group={str(k): int(v) for k, v in results.group.value_counts().items()},
            by_analysis_group={str(k): int(v) for k, v in
                               results.analysis_group.value_counts().items()},
            headline={name: int((results.in_headline
                                 & (results.analysis_group == name)).sum())
                      for name in HEADLINE_GROUPS},
            figure_status={str(k): int(v) for k, v in
                           results.figure_status.value_counts(dropna=True).items()},
            n_reconstruction=int(results.in_recon.sum()),
            n_ben_variables=int(results.ben_variable.sum()),
            template_match={str(k): int(v) for k, v in
                            results.template_match.value_counts().items()},
            n_without_spherex=int((results.n_exp_ok == 0).sum()),
            exposures_ok_per_star=summarize(results.n_exp_ok.values),
        ),
        controls=state["control"],
        false_positives={q: dict(rate=state["control"][q]["false_positive_rate"],
                                 n=state["control"][q]["n_false_positive"],
                                 n_controls=state["control"][q]["n"],
                                 threshold=state["control"][q]["threshold_median_plus_3sigma"])
                         for q in ("f22", "f35", "f46", "pah")},
        groups=groups,
        test_A=test_a,
        test_B=test_b_evidence(results, epochs, calibration, wise_audit),
        test_C=test_c_evidence(results),
        injections=injected,
        confirmed=[dict(**_star_record(r, STAR_FIELDS),
                        name=r.get("name"), ben13=r.get("ben13"),
                        n_components=r.get("n_components"),
                        template_match=r.template_match,
                        spherex_flag=r.spherex_flag)
                   for _, r in results[results.analysis_group == "confirmed"].iterrows()],
        headline_stars=[_star_record(r, STAR_FIELDS + ["exclusion_reason"])
                        for _, r in results[results.analysis_group.isin(HEADLINE_GROUPS)].iterrows()],
    )
    data.mkdir(parents=True, exist_ok=True)
    results.to_csv(data / "results.csv", index=False)
    spectra_table(results, state).to_csv(data / "spectra.csv", index=False)
    epochs.to_csv(data / "epochs.csv", index=False)
    (data / "evidence.json").write_text(json.dumps(clean(evidence), indent=1) + "\n")
    print(results.analysis_group.value_counts().to_string())
    print("headline", evidence["sample"]["headline"],
          "Test A", test_a["tier_conservative"],
          {q: test_a["primary"][q]["tier"] for q in ("f35", "f46")})
    print(data / "evidence.json")
    return results, evidence


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-dir", help="directory holding the committed tables")
    parser.add_argument("--permutations", type=int, default=20000,
                        help="Monte-Carlo permutations per comparison")
    args = parser.parse_args()
    main(args.data_dir, n_perm=args.permutations)
