"""Offline verification of the Peter Pan SPHEREx result, from the tables alone.

Usage: ``python verify.py``

This runs in a clean clone with no archive cache and no network, in a few
minutes. It can't tell whether IRSA would return the same pixels today, and
it doesn't try to. What it settles is whether the committed tables, the
analysis code, ``evidence.json`` and the figure still describe the same
result, which is the drift a report usually dies of.

Four sections do that work, and each one reports on its own so a failure in
one doesn't hide the others:

1. The input tables carry the expected sample, SPHEREx statuses and WISE
   rows, and ``evidence.json`` agrees with counts taken straight from them.
2. The headline numbers come back out of ``results.csv`` with a few lines
   of NumPy that share no code with ``analysis.py`` -- group medians,
   control medians and scatter, thresholds, the Test A effects -- while
   the diskless controls have to sit near zero, because a template
   pipeline that shifted its own controls wouldn't mean anything on the
   disk stars either.
3. The full analysis reruns in a temporary directory holding only the
   eight input files, at the committed 20,000 permutations per comparison.
   Every value in the fresh ``evidence.json`` and every cell of the fresh
   ``results.csv``, ``spectra.csv`` and ``epochs.csv`` then has to match
   the committed copy, so the check covers far more than the numbers the
   README happens to quote.
4. The figure redraws from the committed tables into a temporary PNG.

Network use can't slip through quietly. This module never imports
``sample.py`` or ``archive.py``, the two files that know how to fetch
anything, and it blocks socket connections before the investigation's own
code is even imported. A library that tried to reach out would fail the
run loudly rather than quietly filling a cache.

The pinned counts and headline values below are deliberate. Refreshing the
data should fail this check until someone updates them alongside the
report, instead of letting the numbers move on their own.
"""

import contextlib
import importlib.util
import io
import json
import math
import shutil
import socket
import struct
import sys
import tempfile
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# Everything analysis.py reads. The rerun directory gets these and nothing
# else, so a missing input can't be papered over by a committed output.
INPUTS = ("sample.csv", "spherex.csv.gz", "wise.csv.gz", "ben_matches.csv",
          "confirmed.csv", "allwise-quality.csv", "RSR-W1.EE.txt", "RSR-W2.EE.txt")
OUTPUTS = ("results.csv", "spectra.csv", "epochs.csv", "evidence.json")

# Seeds are fixed in analysis.py, so a rerun should land very close to the
# committed bytes. This tolerance absorbs floating-point differences
# between platforms without absorbing a single changed permutation count,
# which would move a p-value by about 5e-5.
RTOL, ATOL = 1e-8, 1e-10

EXPECTED = dict(
    n_sample=462,
    by_group=dict(diskless=218, old=137, young=88, confirmed=19),
    by_analysis_group=dict(diskless=218, young=88, old_25plus=69,
                           old_10_25=50, confirmed=19, old_reconstruction=18),
    headline=dict(young=70, old_10_25=15, old_25plus=39),
    n_ben_matches=121,
    ben_figure_status=dict(exact=101, secure=18, probable=2),
    n_confirmed_rows=21,
    n_confirmed_systems=19,
    n_spherex_rows=199709,
    spherex_status=dict(ok=189541, core=7049, masked=2023, edge=1096),
    n_spherex_ok=189293,  # fitted, finite, and inside the bin grid
    n_wise_rows_raw=188878,
    wise_by_survey=dict(NEOWISE=169657, AllWISE=19221),
    epochs_by_survey=dict(NEOWISE=9436, SPHEREx=1502, AllWISE=969),
    n_ben_variables=32,
    n_permutations=20000,
    test_c=dict(n_severely_blended=186, n_deblended_away=1),
    tier="Probable",
    # Test A, old 10-25 Myr minus old >25 Myr.
    primary=dict(
        f35=dict(effect=0.26440791903504124, p=0.000599970001499925),
        f46=dict(effect=0.46050629522791703, p=9.99950002499875e-05),
    ),
    control_threshold=dict(f22=0.11555022318339331, f35=0.12703812403100243,
                           f46=0.16291576304299984, pah=0.06033670523989107),
)


def _block_network():
    def blocked(*args, **kwargs):
        raise RuntimeError(
            "verify.py blocked a network connection; the offline check "
            "must run from the committed tables alone")

    socket.socket.connect = blocked
    socket.socket.connect_ex = blocked
    socket.create_connection = blocked
    socket.getaddrinfo = blocked


def _load(name):
    """One sibling module under a unique name, without touching sys.path."""
    spec = importlib.util.spec_from_file_location(f"peter_pan_verify_{name}",
                                                  HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _expect(failures, condition, message):
    if not condition:
        failures.append(message)


def _close(failures, name, got, expected, rtol=RTOL, atol=ATOL):
    if got is None or expected is None or not np.isfinite(got) \
            or not math.isclose(got, expected, rel_tol=rtol, abs_tol=atol):
        failures.append(f"{name}: {got!r}, expected {expected!r}")


def _counts(series):
    return {str(k): int(v) for k, v in series.value_counts(dropna=True).items()}


def _robust_sigma(values):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    return float(1.4826 * np.median(np.abs(v - np.median(v))))


def _booleans(series):
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().isin(("true", "1", "1.0"))


def check_inputs(evidence):
    """Sample, SPHEREx and WISE counts, taken straight from the tables."""
    failures = []
    for name in INPUTS + OUTPUTS:
        _expect(failures, (DATA / name).is_file(), f"data/{name} is missing")
    if failures:
        return failures, "missing committed files"

    sample = pd.read_csv(DATA / "sample.csv", dtype=dict(id=str, group=str))
    ben = pd.read_csv(DATA / "ben_matches.csv", dtype=dict(status=str))
    confirmed = pd.read_csv(DATA / "confirmed.csv", dtype=dict(system=str))
    _expect(failures, len(sample) == EXPECTED["n_sample"],
            f"sample rows: {len(sample)}, expected {EXPECTED['n_sample']}")
    _expect(failures, not sample.id.duplicated().any(),
            "sample.csv repeats an id")
    _expect(failures, _counts(sample.group) == EXPECTED["by_group"],
            f"sample groups: {_counts(sample.group)}")
    _expect(failures, len(ben) == EXPECTED["n_ben_matches"]
            and _counts(ben.status) == EXPECTED["ben_figure_status"],
            f"Ben matches: {len(ben)} rows, {_counts(ben.status)}")
    _expect(failures, (len(confirmed), confirmed.system.nunique())
            == (EXPECTED["n_confirmed_rows"], EXPECTED["n_confirmed_systems"]),
            f"confirmed: {len(confirmed)} rows, "
            f"{confirmed.system.nunique()} systems")
    for band in ("W1", "W2"):
        curve = np.loadtxt(DATA / f"RSR-{band}.EE.txt")
        _expect(failures, curve.ndim == 2 and curve.shape[1] >= 2
                and np.isfinite(curve).all() and curve[:, 1].max() > 0,
                f"RSR-{band} isn't a finite response curve")

    spx = pd.read_csv(DATA / "spherex.csv.gz", dtype=dict(id=str, status=str),
                      usecols=["id", "status", "wl", "flux", "mjd"])
    wise = pd.read_csv(DATA / "wise.csv.gz", dtype=dict(id=str, survey=str),
                       usecols=["id", "survey"])
    statuses = _counts(spx.status.str.split(":").str[0])
    _expect(failures, len(spx) == EXPECTED["n_spherex_rows"],
            f"SPHEREx rows: {len(spx)}, expected {EXPECTED['n_spherex_rows']}")
    _expect(failures, statuses == EXPECTED["spherex_status"],
            f"SPHEREx statuses: {statuses}")
    _expect(failures, len(wise) == EXPECTED["n_wise_rows_raw"]
            and _counts(wise.survey) == EXPECTED["wise_by_survey"],
            f"WISE rows: {len(wise)}, {_counts(wise.survey)}")
    known = set(sample.id)
    for name, table in (("SPHEREx", spx), ("WISE", wise)):
        _expect(failures, set(table.id) == known,
                f"{name} covers {table.id.nunique()} ids, not exactly the sample")

    # The usable exposures, rebuilt from the registered bin grid rather
    # than taken from analysis.py: 0.02 dex from 0.74 um, ok status, and
    # finite wavelength and flux, with negative fluxes kept.
    edges = 10 ** np.arange(np.log10(0.74), np.log10(5.05) + 0.02, 0.02)
    ok = spx[(spx.status == "ok") & np.isfinite(spx.wl) & np.isfinite(spx.flux)]
    ok = ok[(ok.wl >= edges[0]) & (ok.wl < edges[-1])]
    _expect(failures, len(ok) == EXPECTED["n_spherex_ok"],
            f"usable SPHEREx exposures: {len(ok)}, "
            f"expected {EXPECTED['n_spherex_ok']}")
    _expect(failures, (ok.flux < 0).any(),
            "no negative ok fluxes survive, so faint bins would be biased up")

    inputs = evidence["inputs"]
    recorded = dict(
        n_sample=len(sample), n_spherex_rows=len(spx), n_spherex_ok=len(ok),
        spherex_status=statuses, n_wise_rows_raw=len(wise),
        n_ben_matches=len(ben), ben_figure_status=_counts(ben.status))
    for key, value in recorded.items():
        _expect(failures, inputs.get(key) == value,
                f"evidence inputs.{key}: {inputs.get(key)!r}, table says {value!r}")
    _close(failures, "evidence spherex_mjd_range[0]",
           inputs["spherex_mjd_range"][0], float(ok.mjd.min()))
    _close(failures, "evidence spherex_mjd_range[1]",
           inputs["spherex_mjd_range"][1], float(ok.mjd.max()))
    _expect(failures, inputs.get("n_permutations") == EXPECTED["n_permutations"],
            f"evidence permutations: {inputs.get('n_permutations')}")
    detail = (f"{len(sample)} stars, {len(spx):,} SPHEREx rows "
              f"({len(ok):,} usable), {len(wise):,} WISE rows")
    return failures, detail


def check_headline(evidence):
    """The headline out of results.csv, with no analysis.py code involved."""
    failures = []
    results = pd.read_csv(DATA / "results.csv", dtype=dict(id=str, group=str,
                                                           analysis_group=str))
    sample_ids = pd.read_csv(DATA / "sample.csv", dtype=dict(id=str),
                             usecols=["id"]).id
    _expect(failures, list(results.id) == list(sample_ids),
            "results.csv ids don't match sample.csv in order")
    _expect(failures,
            _counts(results.analysis_group) == EXPECTED["by_analysis_group"],
            f"analysis groups: {_counts(results.analysis_group)}")
    headline = _booleans(results.in_headline)
    blended = _booleans(results.severely_blended)
    deblended = _booleans(results.deblended_away)
    counts = {name: int((headline & (results.analysis_group == name)).sum())
              for name in EXPECTED["headline"]}
    _expect(failures, counts == EXPECTED["headline"], f"headline counts: {counts}")
    _expect(failures, not (headline & (blended | deblended)).any(),
            "a Test C exclusion is still in the headline")
    _expect(failures, evidence["sample"]["headline"] == counts
            and evidence["sample"]["by_analysis_group"]
            == EXPECTED["by_analysis_group"]
            and evidence["sample"]["by_group"] == EXPECTED["by_group"],
            "evidence sample counts disagree with the tables")
    _expect(failures, bool(np.isfinite(results.loc[headline, ["f35", "f46"]]).all().all()),
            "a headline star has no finite f35/f46")

    # Group sizes and medians for every quoted excess. Headline groups
    # mean the headline subset in the evidence, while the confirmed,
    # diskless and reconstruction groups keep all of their stars.
    quantities = ("f22", "f35", "f46", "pah",
                  "pair_D1D4", "pair_D2D5", "pair_D3D6")
    groups = {}
    for name, recorded in evidence["groups"].items():
        frame = results[results.analysis_group == name]
        if name in EXPECTED["headline"]:
            frame = frame[headline[frame.index]]
            _expect(failures, recorded["n_before_exclusions"]
                    == int((results.analysis_group == name).sum()),
                    f"{name} n_before_exclusions disagrees")
        groups[name] = frame
        _expect(failures, recorded["n"] == len(frame),
                f"{name}: evidence n={recorded['n']}, table has {len(frame)}")
        for quantity in quantities:
            values = frame[quantity].dropna()
            _expect(failures, recorded[quantity]["n"] == len(values),
                    f"{name}.{quantity} n disagrees")
            _close(failures, f"{name}.{quantity} median",
                   recorded[quantity]["median"], float(values.median()))

    # The controls are the ruler, so they get checked as a ruler: centred
    # near zero, with the scatter, threshold and false positives that the
    # evidence claims. Half a control sigma is generous for a median of
    # 218 leave-one-out controls, and the committed medians sit well
    # inside it.
    controls = groups["diskless"]
    for quantity in ("f22", "f35", "f46", "pah"):
        values = controls[quantity].dropna().values
        median, sigma = float(np.median(values)), _robust_sigma(values)
        threshold = median + 3 * sigma
        recorded = evidence["controls"][quantity]
        _expect(failures, abs(median) < 0.5 * sigma and abs(median) < 0.01,
                f"diskless {quantity} median {median:.4f} isn't near zero "
                f"(control sigma {sigma:.4f})")
        _close(failures, f"controls.{quantity} median", recorded["median"], median)
        _close(failures, f"controls.{quantity} sigma",
               recorded["robust_sigma"], sigma)
        _close(failures, f"controls.{quantity} threshold",
               recorded["threshold_median_plus_3sigma"], threshold)
        _close(failures, f"pinned {quantity} threshold", threshold,
               EXPECTED["control_threshold"][quantity])
        false_positives = int((values > threshold).sum())
        _expect(failures, recorded["n_false_positive"] == false_positives
                and evidence["false_positives"][quantity]["n"] == false_positives,
                f"{quantity} false positives: table has {false_positives}")
    for quantity in ("pair_D1D4", "pair_D2D5", "pair_D3D6"):
        values = controls[quantity].dropna().values
        median = float(np.median(values))
        _expect(failures, abs(median) < 0.5 * _robust_sigma(values),
                f"diskless {quantity} median {median:.4f} isn't near zero")

    for quantity, pinned in EXPECTED["primary"].items():
        a = groups["old_10_25"][quantity].dropna()
        b = groups["old_25plus"][quantity].dropna()
        effect = float(a.median() - b.median())
        recorded = evidence["test_A"]["primary"][quantity]
        _expect(failures, (recorded["n_a"], recorded["n_b"]) == (len(a), len(b)),
                f"Test A {quantity} group sizes disagree")
        _close(failures, f"Test A {quantity} median_a",
               recorded["median_a"], float(a.median()))
        _close(failures, f"Test A {quantity} median_b",
               recorded["median_b"], float(b.median()))
        _close(failures, f"Test A {quantity} effect",
               recorded["effect_median_a_minus_b"], effect)
        _close(failures, f"pinned Test A {quantity} effect", effect,
               pinned["effect"])
        _close(failures, f"pinned Test A {quantity} p",
               recorded["permutation_p_stratified"], pinned["p"])
        _expect(failures, recorded["tier"] == EXPECTED["tier"],
                f"Test A {quantity} tier: {recorded['tier']}")
        _expect(failures, recorded["n_permutations"] == EXPECTED["n_permutations"],
                f"Test A {quantity} ran {recorded['n_permutations']} permutations")
    _expect(failures, evidence["test_A"]["tier_conservative"] == EXPECTED["tier"],
            f"conservative tier: {evidence['test_A']['tier_conservative']}")

    test_c = evidence["test_C"]
    _expect(failures,
            (int(blended.sum()), int(deblended.sum()))
            == (EXPECTED["test_c"]["n_severely_blended"],
                EXPECTED["test_c"]["n_deblended_away"])
            == (test_c["n_severely_blended"], test_c["n_deblended_away"]),
            f"Test C counts: {int(blended.sum())} blended, "
            f"{int(deblended.sum())} deblended away")
    ben_variables = int(_booleans(results.ben_variable).sum())
    _expect(failures, ben_variables == EXPECTED["n_ben_variables"]
            == evidence["test_B"]["ben_variables"]["n_stars"],
            f"Ben variables: table has {ben_variables}")

    spectra = pd.read_csv(DATA / "spectra.csv", dtype=dict(id=str),
                           usecols=["id", "bin"])
    epochs = pd.read_csv(DATA / "epochs.csv", dtype=dict(id=str, survey=str),
                          usecols=["id", "survey"])
    _expect(failures, len(spectra) == EXPECTED["n_sample"] * 42
            and set(spectra.id) == set(sample_ids)
            and bool((spectra.groupby("id").bin.nunique() == 42).all()),
            f"spectra.csv: {len(spectra)} rows, not 42 bins per star")
    _expect(failures, _counts(epochs.survey) == EXPECTED["epochs_by_survey"]
            == evidence["test_B"]["epochs_by_survey"],
            f"epochs by survey: {_counts(epochs.survey)}")
    oldest = results[results.analysis_group == "old_25plus"]
    _expect(failures, len(oldest) == 69 and (oldest.f46 < .50).all(), "oldest excess ceiling")
    _close(failures, "largest f46", oldest.f46.max(), .46658087633356193)
    review = evidence["retrospective"]
    ref = review["cluster"]["clean"]["f46"]
    _expect(failures, [ref["extreme"], ref["total"]] == [643, 6435], "cluster comparison")
    xfer = review["hold_cluster"]
    _expect(failures, xfer["n_above_half"] == 1 and xfer["detections"] == 11,
            "cluster-excluded reassessment of 69 oldest candidates")
    _close(failures, "held-cluster maximum", xfer["old_max"], .5054402275434324)
    pair = review["pairs"][1]
    _expect(failures, pair["original_shared_templates"] == 23, "template dependence")
    _expect(failures, [pair["n"], pair["candidate_only"], pair["control_only"]] ==
            [27, 5, 1], "paired excess flags")
    _close(failures, "paired discordant reference", pair["discordant_p"], .21875)
    _expect(failures, review["wise"]["poor_profile"] == [[0, 0], [12, 13]],
            "long-band quality check")
    detail = (f"headline {counts['young']}/{counts['old_10_25']}/"
              f"{counts['old_25plus']}, controls near zero, "
              f"Test A {EXPECTED['tier']} in f35 and f46")
    return failures, detail


# Identifiers and labels have to match exactly. Reading a 19-digit Gaia id
# as a float would quietly round it, and a relative tolerance on top of
# that wouldn't notice a different star.
TEXT_COLUMNS = set(
    "id group cluster gaia_dr2 cc_flags figure_status matched_to age_text "
    "name source ben13 park_class short_name template_ids template_match "
    "analysis_group age_bin exclusion_reason spherex_flag survey flag "
    "flag_W1 flag_W2".split())


def _compare_json(fresh, committed, path="evidence", failures=None, leaves=None):
    """Every value in two JSON trees, exact except for computed floats."""
    failures = [] if failures is None else failures
    leaves = [0] if leaves is None else leaves
    if isinstance(committed, dict):
        if not isinstance(fresh, dict) or set(fresh) != set(committed):
            failures.append(f"{path}: keys differ")
            return failures, leaves[0]
        for key in committed:
            _compare_json(fresh[key], committed[key], f"{path}.{key}",
                          failures, leaves)
    elif isinstance(committed, list):
        if not isinstance(fresh, list) or len(fresh) != len(committed):
            failures.append(
                f"{path}: {len(fresh) if isinstance(fresh, list) else 'not a list'}"
                f" entries, expected {len(committed)}")
            return failures, leaves[0]
        for i, (a, b) in enumerate(zip(fresh, committed)):
            _compare_json(a, b, f"{path}[{i}]", failures, leaves)
    else:
        leaves[0] += 1
        numeric = (isinstance(fresh, (int, float))
                   and isinstance(committed, (int, float))
                   and not isinstance(fresh, bool)
                   and not isinstance(committed, bool))
        if numeric and not (isinstance(fresh, int) and isinstance(committed, int)):
            if not math.isclose(fresh, committed, rel_tol=RTOL, abs_tol=ATOL):
                failures.append(f"{path}: rerun {fresh!r}, committed {committed!r}")
        elif fresh != committed or type(fresh) is not type(committed):
            failures.append(f"{path}: rerun {fresh!r}, committed {committed!r}")
    return failures, leaves[0]


def _compare_csv(fresh_path, committed_path):
    """Two output tables cell by cell, in row order."""
    name = committed_path.name
    fresh = pd.read_csv(fresh_path, dtype=str, keep_default_na=False)
    committed = pd.read_csv(committed_path, dtype=str, keep_default_na=False)
    if list(fresh.columns) != list(committed.columns):
        return [f"{name}: columns differ"], 0
    if len(fresh) != len(committed):
        return [f"{name}: rerun has {len(fresh)} rows, "
                f"committed has {len(committed)}"], 0
    failures = []
    for column in committed.columns:
        a, b = fresh[column], committed[column]
        numbers_a = pd.to_numeric(a.replace("", np.nan), errors="coerce")
        numbers_b = pd.to_numeric(b.replace("", np.nan), errors="coerce")
        numeric = column not in TEXT_COLUMNS and bool(
            (numbers_a.notna() | (a == "")).all()
            and (numbers_b.notna() | (b == "")).all()
            and (a != "").any())
        if numeric:
            same = ((a == "") == (b == "")) & (
                (a == "") | np.isclose(numbers_a, numbers_b,
                                        rtol=RTOL, atol=ATOL, equal_nan=True))
        else:
            same = a == b
        if not bool(same.all()):
            i = int(np.flatnonzero(~same)[0])
            failures.append(
                f"{name}.{column}: {int((~same).sum())} of {len(b)} rows differ, "
                f"first at row {i} (rerun {a.iloc[i]!r}, "
                f"committed {b.iloc[i]!r})")
    return failures, len(committed) * len(committed.columns)


def check_rerun(evidence):
    """The whole analysis again, from the eight inputs and nothing else."""
    failures = []
    analysis = _load("analysis")
    with tempfile.TemporaryDirectory(prefix="peter-pan-verify-") as tmp:
        work = Path(tmp)
        for name in INPUTS:
            shutil.copyfile(DATA / name, work / name)
        _expect(failures, sorted(p.name for p in work.iterdir()) == sorted(INPUTS),
                "the rerun directory holds more than the committed inputs")
        started = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            analysis.main(work, n_perm=EXPECTED["n_permutations"])
        elapsed = time.time() - started
        for name in OUTPUTS:
            _expect(failures, (work / name).is_file(),
                    f"the rerun didn't write {name}")
        if failures:
            return failures, f"analysis rerun took {elapsed:.0f}s"
        fresh = json.loads((work / "evidence.json").read_text(encoding="utf-8"))
        mismatches, leaves = _compare_json(fresh, evidence)
        failures += mismatches[:20]
        if len(mismatches) > 20:
            failures.append(f"evidence.json: and {len(mismatches) - 20} "
                            "more values differ")
        cells = 0
        for name in ("results.csv", "spectra.csv", "epochs.csv"):
            mismatches, count = _compare_csv(work / name, DATA / name)
            failures += mismatches
            cells += count
    detail = (f"analysis rerun in {elapsed:.0f}s at "
              f"{EXPECTED['n_permutations']:,} permutations, "
              f"{leaves:,} evidence values and {cells:,} table cells compared")
    return failures, detail


def check_figure(evidence):
    """The figure again, from the committed tables."""
    failures = []
    committed = HERE / "peter-pan-spherex.png"
    _expect(failures, committed.is_file()
            and committed.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n",
            "the committed figure isn't a PNG")
    figure = _load("figure")
    size = None
    with tempfile.TemporaryDirectory(prefix="peter-pan-figure-") as tmp:
        output = Path(tmp) / "peter-pan-spherex.png"
        with contextlib.redirect_stdout(io.StringIO()):
            figure.main(DATA, output)
        blob = output.read_bytes() if output.is_file() else b""
        _expect(failures, blob[:8] == b"\x89PNG\r\n\x1a\n",
                "the redrawn figure isn't a PNG")
        _expect(failures, len(blob) > 50000,
                f"the redrawn figure is only {len(blob)} bytes")
        # Bytes aren't compared, because fonts and Matplotlib versions move
        # them without moving a star. The canvas shouldn't move, though.
        size = struct.unpack(">II", blob[16:24]) if len(blob) >= 24 else None
        _expect(failures, size == (2700, 2300),
                f"the redrawn figure is {size}, expected (2700, 2300)")
    return failures, (f"figure redrawn at {size[0]}x{size[1]}"
                      if size else "no figure")


def check():
    _block_network()
    started = time.time()
    try:
        evidence = json.loads((DATA / "evidence.json").read_text(encoding="utf-8"))
    except Exception:
        print(f"FAIL evidence.json couldn't be read\n{traceback.format_exc()}")
        return 1
    sections = (("input tables", check_inputs),
                ("headline from results.csv", check_headline),
                ("full analysis rerun", check_rerun),
                ("figure", check_figure))
    failed = 0
    for name, run in sections:
        began = time.time()
        try:
            failures, detail = run(evidence)
        except Exception:
            failures, detail = [traceback.format_exc()], "the section raised"
        elapsed = time.time() - began
        if failures:
            failed += 1
            print(f"FAIL {name} ({elapsed:.1f}s): {detail}")
            for failure in failures:
                for line in str(failure).rstrip().splitlines():
                    print(f"       {line}")
        else:
            print(f"PASS {name} ({elapsed:.1f}s): {detail}")
    total = time.time() - started
    if failed:
        print(f"\n{failed} of {len(sections)} sections failed in {total:.0f}s, "
              "offline and without a cache. The committed tables, evidence "
              "and figure don't all describe the same result yet.")
        return 1
    print(f"\nAll {len(sections)} sections passed in {total:.0f}s, offline and "
          "without a cache: the committed tables reproduce evidence.json, "
          "the output tables and the figure.")
    return 0


if __name__ == "__main__":
    sys.exit(check())
