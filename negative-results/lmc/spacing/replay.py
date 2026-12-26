"""Rebuild all spacing products from the public catalogs, selection and image data."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def hashes():
    def core(p):
        raw = p.read_bytes()
        return raw.replace(b"\r\n",b"\n") if p.suffix==".json" else raw
    return {p.name:hashlib.sha256(core(p)).hexdigest()
            for p in HERE.iterdir() if p.suffix in (".png",".json")}


def run(where,script,*args):
    print("Replaying",script,flush=True)
    subprocess.run([sys.executable,str(where/(script+".py")),*args],check=True)


if __name__=="__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--with-inputs",action="store_true",help="Also rebuild the earlier localization study")
    opt = arg.parse_args()
    if opt.with_inputs:
        run(HERE.parent,"replay")
    before = hashes()
    for key in ("profiles","diagnostics","overlap","asymmetry","clock"):
        run(HERE,key)
    # roman.py independently regenerates and checks the frozen visit list.
    run(HERE,"roman","--fetch")
    run(HERE,"gaps")
    run(HERE,"plot")
    run(HERE,"check")
    after = hashes()
    print(len(after),"products. Files changed since start",
          sorted(k for k in set(before)|set(after) if before.get(k)!=after.get(k)))
