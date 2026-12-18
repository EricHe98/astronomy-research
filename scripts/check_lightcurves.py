"""Check the released M13G tables offline with only the Python standard library.

This refits the exported, nuisance-corrected fluxes. It does not extract pixels,
estimate the nuisance trends anew, or provide an independent detection.
"""
import csv
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "evidence"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def check_close(value, expected, name, tol=1e-8):
    check(math.isclose(value, expected, rel_tol=0, abs_tol=tol),
          f"{name}: got {value}, expected {expected}")


def refit(month, n, orbit):
    prefix = f"m13_G_{month}"
    curve = rows(DATA / f"{prefix}_lightcurve.csv")
    saved = json.loads((DATA / f"{prefix}_fit.json").read_text(encoding="utf-8"))
    check(len(curve) == len({r["dataset"] for r in curve}) == n == saved["primary"]["n"],
          f"{month}: unexpected number of unique exposures")
    period, epoch = float(orbit["period_days"]), float(orbit["epoch_mjd"])
    cc = ss = cs = cy = sy = 0.0
    for row in curve:
        phase = ((float(row["bmjd_tdb"]) - epoch) / period) % 1
        check_close(phase, float(row["phase"]), row["dataset"])
        x = math.pi * float(row["exposure_s"]) / (86400 * period)
        response = math.sin(x) / x
        c = math.cos(math.tau * phase) * response
        s = math.sin(math.tau * phase) * response
        y = float(row["nuisance_corrected_uJy"])
        cc += c * c
        ss += s * s
        cs += c * s
        cy += c * y
        sy += s * y

    # The exported curve already has the fitted zero point and trends removed.
    det = cc * ss - cs**2
    cosine = (ss * cy - cs * sy) / det
    sine = (cc * sy - cs * cy) / det
    amp = math.hypot(cosine, sine)
    peak = (math.atan2(sine, cosine) / math.tau) % 1
    check_close(amp, saved["primary"]["amp"], "semi-amplitude")
    check_close(peak, saved["primary"]["phase"], "phase of maximum")
    controls = rows(DATA / f"{prefix}_controls.csv")
    check(len(controls) == saved["controls"], "control count mismatch")
    higher = sum(float(r["snr"]) >= saved["primary"]["snr"] for r in controls)
    check_close((1 + higher) / (1 + len(controls)), saved["empirical_p"], "rank p")
    print(f"2026-{month}: {n} exposures, {amp:.5f} uJy, phase {peak:.5f}, "
          f"{higher}/{len(controls)} controls at least as high")
    return peak, curve


def main():
    orbit = next(row for row in rows(ROOT / "seeds/m13.csv")
                 if row["object"] == "PSR J1641+3627G")
    october, _ = refit("10", 90, orbit)
    november, curve = refit("11", 721, orbit)
    change = (november - october + 0.5) % 1 - 0.5
    comparison = json.loads((DATA / "m13_epoch_prediction.json").read_text(encoding="utf-8"))
    check_close(change, comparison["phase_change_cycles"], "phase difference")
    selection = rows(DATA / "m13_nov_selection.csv")
    stamps = rows(DATA / "m13_nov_stamps.csv")
    by_id = {r["dataset"]: r for r in stamps}
    check(len(stamps) == len(by_id) == len(selection) == 728, "scheduled count mismatch")
    check(set(by_id) == {r["dataset"] for r in selection}, "selection ledger mismatch")
    check({r["dataset"] for r in selection if r["used"] == "True"} ==
          {r["dataset"] for r in curve}, "light curve and exposure selection disagree")
    for row in curve:
        stamp = by_id[row["dataset"]]
        check((stamp["version"], stamp["data_sha256"]) ==
              (row["version"], row["science_cutout_sha256"]), row["dataset"])
    print(f"November minus October: {change:+.5f} cycles. November ledgers agree.")


if __name__ == "__main__":
    main()
