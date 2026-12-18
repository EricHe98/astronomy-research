"""Retrieve only the two April ACS/WFC images reserved for the color test."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import time

from astropy.io import fits
import requests

from discovery_frames import BASE, OUT, write

ACS = BASE.parent/"acs"
SIZE = {"jfhl0n010_drc.fits":290433600, "jfhl0n020_drc.fits":214444800}
URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/"
LEDGER = OUT/"acs_frames.json"


def fetch(name):
    path = ACS/name
    temp = ACS/(name+".part")
    total = SIZE[name]
    if not path.exists():
        with requests.Session() as session, temp.open("ab") as stream:
            while stream.tell()<total:
                first = stream.tell()
                last = min(first+8*1024**2,total)-1
                for attempt in range(4):
                    try:
                        response = session.get(URL+name,headers={"Range":f"bytes={first}-{last}"},
                                               timeout=(15,90))
                        response.raise_for_status()
                        cr = response.headers.get("Content-Range")
                        if response.status_code!=206 or cr!=f"bytes {first}-{last}/{total}":
                            raise ValueError(f"Unexpected byte range {cr}")
                        if len(response.content)!=last-first+1:
                            raise ValueError("Partial read")
                        stream.write(response.content)
                        break
                    except requests.RequestException:
                        if attempt==3:
                            raise
                        time.sleep(3*(attempt+1))
        if temp.stat().st_size!=total:
            raise ValueError("Wrong file length")
        temp.replace(path)
    with path.open("rb") as f:
        digest = hashlib.file_digest(f,"sha256").hexdigest()
    with fits.open(path,memmap=True) as hdus:
        prim = hdus[0].header
        if prim["PROPOSID"]!=17776 or prim["DATE-OBS"]!="2025-04-02":
            raise ValueError("Wrong observing epoch")
        headers = [h.verify_checksum() for h in hdus]
        ds = [h.verify_datasum() for h in hdus]
        if 0 in ds or 0 in headers:
            raise ValueError("Bad FITS checksum")
        result = dict(url=URL+name,sha256=digest,bytes=path.stat().st_size,
                      filter=[prim["FILTER1"],prim["FILTER2"]],start=prim["DATE-OBS"]+"T"+prim["TIME-OBS"],
                      exptime=prim["EXPTIME"],product=name,extensions=[h.name for h in hdus],
                      data_checks=ds,hdu_checks=headers,unit=hdus["SCI"].header["BUNIT"])
        print(name,result,flush=True)
        return result


def main():
    ACS.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        rows = list(pool.map(fetch,SIZE))
    if LEDGER.exists() and json.loads(LEDGER.read_text())!=rows:
        raise ValueError("Archive products differ from the dated ledger")
    write(LEDGER,rows)


if __name__=="__main__":
    main()
