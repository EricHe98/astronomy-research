"""Read only the four KOI-284 PDF members of the IPAC DR25 probability archive."""
import hashlib
import io
import re
import tarfile

from pypdf import PdfReader
import requests
from footprints import CACHE, OUT, save

URL = "https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/docs/appPdfReports_20170420.tar"
PAT = re.compile(rb"kplr(\d{9})_K(\d{5})_(\d\d)_dr25_app\.pdf\x00")
KIC = 6021275


def pieces(offset,size):
    path = CACHE/f"app_{offset}_{size}.bin"
    if not path.exists():
        with requests.get(URL,headers={"Range":f"bytes={offset}-{offset+size-1}"},
                          timeout=60,stream=True) as r:
            r.raise_for_status()
            if r.status_code!=206 or not r.headers["Content-Range"].startswith(f"bytes {offset}-"):
                raise IOError("Expected partial content")
            path.write_bytes(r.content)
    return path.read_bytes()


def headers(start,data):
    for m in PAT.finditer(data):
        j = m.start()
        if (start+j)%512 or j+512>len(data):
            continue
        hdr = tarfile.TarInfo.frombuf(data[j:j+512],encoding="ascii",errors="strict")
        yield int(m[1]),int(m[2]),int(m[3]),start+j+512,hdr.size,hdr.name


def locate():
    lo,hi = 0,1019637760
    span = 1024**2
    while hi-lo>2*span:
        mid = ((lo+hi)//1024)*512
        row = next(headers(mid,pieces(mid,span)))
        if row[0]<KIC:
            lo = mid
        elif row[0]>KIC:
            hi = mid
        else:
            lo,hi = mid-span,mid+span
    start = lo-span
    rows = list(headers(start,pieces(start,hi+span-start)))
    return sorted(r for r in rows if r[0]==KIC and r[1]==284)


def main():
    rows = locate()
    if [r[2] for r in rows]!=[1,2,3,4]:
        raise ValueError("Archive order changed")
    records = []
    for kic,koi,i,offset,size,name in rows:
        data = pieces(offset,size)
        assert len(data)==size and data.startswith(b"%PDF")
        page = PdfReader(io.BytesIO(data)).pages[0].extract_text()
        text = " ".join(page.split())
        probabilities = {}
        for target in ("KIC 6021275","hiresKIC 22000306"):
            match = re.search(re.escape(target)+r" [0-9.]+ ([0-9.]+) ",text)
            probabilities[target] = float(match[1])
        print(name,probabilities)
        records.append(dict(name=name,start=offset,size=size,sha256=hashlib.sha256(data).hexdigest(),
                            probabilities=probabilities))
    save(OUT/"prior.json",dict(url=URL,members=records))


if __name__=="__main__":
    main()
