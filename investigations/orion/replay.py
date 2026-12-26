"""Rebuild the public Orion investigation in discovery and validation order."""
from pathlib import Path
import hashlib
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STAGES = ["inventory","prior","images webb","images wfi18","registration WFI18","motion WFI18",
          "regions WFI18","images wfi16","registration WFI16","motion WFI16","regions WFI16",
          "controls","score","images wide","wide","stationary","robustness","figure","check"]


def hashes():
    def core(p):
        data = p.read_bytes()
        return data.replace(b"\r\n",b"\n") if p.suffix==".json" else data
    return {p.name:hashlib.sha256(core(p)).hexdigest() for p in HERE.iterdir()
            if p.suffix in (".json",".png")}


if __name__=="__main__":
    before = hashes()
    for s in STAGES:
        name,*args = s.split()
        print("Replaying",s,flush=True)
        subprocess.run([sys.executable,str(HERE/(name+".py")),*args],check=True)
    after = hashes()
    print(len(after),"products. Files changed since start",
          sorted(k for k in set(before)|set(after) if before.get(k)!=after.get(k)))
