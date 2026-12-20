"""Compare retained responses to the release manifests, without making requests."""
from pathlib import Path
from hashlib import sha256
import csv
from collections import Counter
from argparse import ArgumentParser

HERE=Path(__file__).resolve().parent
CACHE=HERE.parents[1]/"data/cache/eclipse-aliases"


def digest(p):
    with p.open("rb") as f:
        h=sha256()
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
        return h.hexdigest()


def check(name,reference,actual):
    if reference!=actual:
        raise ValueError("Digest mismatch for "+name)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--images",action="store_true",help="Also decode 594 TESS cutouts with Astropy")
    args=parser.parse_args()
    count=Counter()
    used={}
    for f in sorted(HERE.glob("*_sources.csv"))+[HERE/"nsc_metadata.csv"]:
        with f.open(encoding="utf-8",newline="") as rows:
            for row in csv.DictReader(rows):
                name=row["file"]
                if name in used:
                    check(name,row["sha256"],used[name])
                    continue
                raw=(CACHE/name).read_bytes()
                if name.startswith(("gaia_","nsc_")):
                    raw=b"\n".join(sorted(raw.splitlines()))
                elif "viz-bin/asu-tsv" in row["url"] or "tap-server/tap/sync" in row["url"]:
                    raw=b"\n".join(sorted(l for l in raw.splitlines() if l and not l.startswith(b"#")))
                used[name]=sha256(raw).hexdigest()
                check(name,row["sha256"],used[name])
                count["responses"]+=1
    for tag in ["optical_archives","optical_files"]:
        with (HERE/(tag+".csv")).open(encoding="utf-8",newline="") as rows:
            for row in csv.DictReader(rows):
                if row.get("available")=="False":
                    continue
                if tag=="optical_archives":
                    name=f"{row['release']}_{row['area']}.tar.gz"
                else:
                    name=f"{row['release']}/{row['band']}/{row['star']}.dat"
                check(name,row["sha256"],digest(CACHE/"optical"/name))
                count[tag]+=1
    if args.images:
        from cutouts import read,check as image_check,location,roster
        for batch in ["control","pilot","remaining"]:
            data=read("tess_"+batch).merge(roster(batch),validate="one_to_one")
            assert len(data)==len(roster(batch))
            for a in data.itertuples():
                p=location(a)
                computed=image_check(p,a)
                for key in ["array_sha256","names_sha256","wcs_sha256"]:
                    check(p.name+" "+key,getattr(a,key),computed[key])
                count["images"]+=1
    print("PASS",dict(count))


if __name__=="__main__":
    main()
