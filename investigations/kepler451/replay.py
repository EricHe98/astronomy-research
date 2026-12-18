"""Cache-aware public replay. Every new Roman target read has a control gate."""
import json
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent


def run(command):
    script,*args=command.split()
    print("Running",command,flush=True)
    subprocess.run([sys.executable,str(HERE/(script+".py")),*args],check=True,
        env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"))


def main():
    for cmd in ["preflight","infrared_times","prior","wise_fetch","wise_test w1","wise_test w2"]:
        run(cmd)
    for band in ["F213","F184"]:
        run("roman_frames "+band+" controls")
        run("roman_calibrate "+band)
        if not json.loads((HERE/(band+"_calibration.json")).read_text())["pass"]:
            raise RuntimeError("The original comparison pass has changed. Stop before target access.")
        run("roman_frames "+band+" target")
        run("roman_calibrate "+band+" --target")
    for cmd in ["roman_frames F158 controls","mask_test"]:
        run(cmd)
    if json.loads((HERE/"mask_advance.json").read_text())["pass"]:
        raise RuntimeError("Unexpected mask result. Review calibration before any target decision.")
    for cmd in ["field","context","budget","phase_stability","disk","aperture_fetch","spatial","figures","check"]:
        run(cmd)


if __name__=="__main__":
    main()
