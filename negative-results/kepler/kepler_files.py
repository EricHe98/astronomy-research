"""Inventory and cache Kepler long-cadence target pixels and PRFs for one split."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import re
import time

from astropy.io import fits
import requests
from footprints import CACHE, OUT, save
from neighbors import targets

ROOT = "https://archive.stsci.edu/missions/kepler/"
PAIRS = {284:[(3,2),(1,2),(1,3)],1359:[(2,1)],298:[(2,1)],1050:[(2,1)],1781:[(2,1)]}
HALVES = {"early":range(1,9),"late":range(9,18)}


def get_file(relative):
    name = relative.split("/")[-1]
    path = CACHE/name
    if not path.exists():
        for attempt in range(4):
            try:
                r = requests.get(ROOT+relative,timeout=90)
                r.raise_for_status()
                if not (r.content.startswith(b"SIMPLE  =") or r.content.startswith(b"\x1f\x8b")):
                    raise ValueError(name)
                path.write_bytes(r.content)
                break
            except requests.RequestException:
                if attempt==3:
                    raise
                time.sleep(3*(attempt+1))
    return dict(name=name,url=ROOT+relative,sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def fetch(args):
    koi,kic,url = args
    meta = get_file(url)
    header = fits.getheader(CACHE/meta["name"])
    assert header["KEPLERID"]==int(kic)
    prf = "kplr%02d.%d_2011265_prf.fits"%(header["MODULE"],header["OUTPUT"])
    return meta | dict(koi=koi,kic=kic,q=header["QUARTER"],season=header["SEASON"],prf=prf)


def main(half):
    jobs = []
    systems = targets()
    for koi in PAIRS:
        kic = systems[koi]["kepid"].zfill(9)
        sub = f"target_pixel_files/{kic[:4]}/{kic}/"
        r = requests.get(ROOT+sub,timeout=45)
        r.raise_for_status()
        names = sorted(set(re.findall(r"kplr"+kic+r"-[0-9]{13}_lpd-targ\.fits\.gz",r.text)))
        if len(names)<8:
            raise ValueError(f"Check the quarter listing for {kic}")
        for name in names:
            code = int(name.split("-")[1][:13])
            if code>2009131105131 and ((code<=2011073133259)==(half=="early")):
                jobs.append((koi,kic,sub+name))
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(fetch,jobs))
        prfs = sorted(set("fpc/prf/"+z["prf"] for z in rows))
        refs = list(pool.map(get_file,prfs))
    for koi in PAIRS:
        quarters = [z["q"] for z in rows if z["koi"]==koi]
        if not quarters or len(quarters)!=len(set(quarters)) or not set(quarters)<=set(HALVES[half]):
            raise ValueError(quarters)
        print(koi,quarters)
    save(OUT/f"files_{half}.json",dict(pixels=rows,prfs=refs))


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("half",choices=HALVES)
    main(cli.parse_args().half)
