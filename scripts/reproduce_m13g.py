"""Check the published light curves, or rebuild them in a separate workspace."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
INPUTS = (
    "M13_NOVEMBER_TEST.md", "m13_method_sha256.json", "m13_inventory.csv",
    "m13_headers.csv", "m13_hugs_neighbors.csv", "m13_pilot.json",
    "m13_nov_gaia.json", "m13_nov_stamps.csv",
)
STEPS = (
    "m13_stamps.py --month 10 --stride 8",
    "m13_stamps.py --month 11 --control-field --stride 8",
    "m13_coverage.py",
    "m13_reduce.py --field G --month 10",
    "m13_validation.py diagnostics --field G --month 10",
    "m13_reduce.py --field Gcontrol --month 11",
    "m13_validation.py calibrate",
    "m13_stamps.py --target G --month 11 --long-visits --workers 8",
    "m13_verify_holdout.py",
    "m13_reduce.py --field G --month 11",
    "m13_validation.py diagnostics --field G --month 11",
    "m13_review_products.py",
    "m13_native_check.py",
    "m13_native_injections.py",
    "m13_epoch_prediction.py",
    "m13_instrument_checks.py --month 10",
    "m13_instrument_checks.py --month 11",
    "m13_waveform.py",
    "m13_decision.py",
    "check_lightcurves.py",
)


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify_method(root):
    manifest = read_json(root / "evidence/m13_method_sha256.json")
    if len(manifest) != 6:
        raise ValueError("Expected six method files")
    for name, expected in manifest.items():
        data = (root / name).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Method differs from the released test: {name}")


def prepare(run):
    """Copy the methods and input ledgers only. Never seed the run with fitted outputs."""
    run.mkdir(parents=True, exist_ok=False)
    for part in ("scripts", "seeds", "evidence"):
        (run / part).mkdir()
    for script in (ROOT / "scripts").glob("*.py"):
        shutil.copyfile(script, run / "scripts" / script.name)
    shutil.copyfile(ROOT / "seeds/m13.csv", run / "seeds/m13.csv")
    for name in INPUTS:
        shutil.copyfile(ROOT / "evidence" / name, run / "evidence" / name)
    verify_method(run)


def compare(run):
    """Use the released numbers as an external reference, outside the work tree."""
    new = run / "evidence"
    ref = ROOT / "evidence"
    decision = read_json(new / "m13_nov_decision.json")
    released = read_json(ref / "m13_nov_decision.json")
    if not decision["all_pass"] or decision["checks"] != released["checks"]:
        raise ValueError("The November decision differs from the release")
    for name, key in (("m13_G_10_fit.json", "primary"), ("m13_G_11_fit.json", "primary"),
                      ("m13_nov_native_fit.json", "fit")):
        actual, expected = (read_json(folder / name)[key] for folder in (new, ref))
        for field in ("n", "amp", "se_amp", "phase", "se_phase"):
            if not math.isclose(actual[field], expected[field], rel_tol=0, abs_tol=1e-6):
                raise ValueError(f"{name} {field}: {actual[field]} vs {expected[field]}")
    print("Both epochs, the native-pixel fit and all November decision checks agree.")


def execute(root, step):
    script, *args = step.split()
    print(f"Running {step}", flush=True)
    subprocess.run([sys.executable, str(root / "scripts" / script), *args],
                   cwd=root, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--pixels", action="store_true",
                      help="Fetch several GB of public cutouts and rerun the full F146 test")
    mode.add_argument("--plan", action="store_true", help="List the steps without downloading")
    parser.add_argument("--run-name", default="m13g-run", help="New folder name under scratch/")
    args = parser.parse_args()
    verify_method(ROOT)
    if args.plan:
        for step in STEPS:
            print("python scripts/" + step)
        return
    if not args.pixels:
        execute(ROOT, "check_lightcurves.py")
        return
    if not __debug__:
        parser.error("The pixel analysis requires assertions enabled")
    if not args.run_name or Path(args.run_name).name != args.run_name or args.run_name in (".", ".."):
        parser.error("Choose a single folder name under scratch/")
    run = ROOT / "scratch" / args.run_name
    if run.exists():
        parser.error("This run already exists. Choose a fresh --run-name or resume manually.")
    prepare(run)
    print(f"Output directory: {run}", flush=True)
    for step in STEPS:
        execute(run, step)
    compare(run)


if __name__ == "__main__":
    main()
