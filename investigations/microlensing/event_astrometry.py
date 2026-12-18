"""Local positional uncertainty from MOA-II events on the same survey chip."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import re

import astropy.units as u
from astropy.coordinates import SkyCoord
from bs4 import BeautifulSoup
import numpy as np
import requests

from discovery_frames import BASE, OUT, write
from registration import URL

IOP = "https://content.cld.iop.org/journals/1538-3881/166/3/107/revision1/ajace689t{}_mrt.txt"
DIGESTS = {3:"b72cdd868f9048084d1edf5e636c4fd9eed36b615fffa336f44b89c082e54c96",
           6:"fa6dbeceb5126b73c864fcf5b651ddcf467c7e3c07c8723e40e1999bf6aa9af8"}
OGLE = "https://ogle.astrouw.edu.pl/ogle4/ews/{}/ews.html"
FIELD = OUT/"moa_gaia_query.json"


def download(path, url):
    if not path.exists():
        r = requests.get(url,timeout=60)
        r.raise_for_status()
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(r.content)
    return path.read_bytes()


def events():
    tables = {}
    for k in (3,6):
        url = IOP.format(k)
        data = download(BASE/url.split("/")[-1],url)
        if hashlib.sha256(data).hexdigest()!=DIGESTS[k]:
            raise ValueError("MOA table changed")
        tables[k] = {r[:11].strip():r for r in data.decode().splitlines() if r.startswith("MOA-9y")}
    if len(tables[3])!=6111 or tables[3].keys()!=tables[6].keys():
        raise ValueError("Incomplete MOA catalog")
    result = []
    for name,a in tables[3].items():
        if not a[12:28].startswith("gb5-9-"):
            continue
        b = tables[6][name]
        result.append(dict(name=name,internal=a[12:28].strip(),position=a[29:54],
                           alert=a[55:67].strip(),peak=float(b[12:22])+2450000,
                           t_e_days=float(b[33:45]),I_catalog=float(a[81:86]) if a[81:86].strip() else None,
                           I_source=float(b[97:102]) if b[97:102].strip() else None))
    return result


def positions(rows):
    return SkyCoord([r["position"] for r in rows],unit=(u.hourangle,u.deg))


def gaia(rows, refresh=False):
    sample = [r for r in rows if None not in (r["I_source"],r["I_catalog"]) and
              abs(r["I_source"]-r["I_catalog"])<.4 and r["I_source"]<18]
    pos = positions(sample)
    q = ("select source_id,ra,dec,pmra,pmdec,ruwe,phot_g_mean_mag,phot_rp_mean_mag,ref_epoch "
         "from gaiadr3.gaia_source where "+" or ".join(
             f"1=contains(point('ICRS',ra,dec),circle('ICRS',{p.ra.deg:.8f},{p.dec.deg:.8f},0.0007))"
             for p in pos)+" order by source_id")
    if not FIELD.exists() or refresh:
        r = requests.get(URL,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),
                         timeout=120)
        r.raise_for_status()
        write(FIELD,dict(query=q,raw=r.text))
    saved = json.loads(FIELD.read_text())
    if saved["query"]!=q:
        raise ValueError("Gaia cone query differs")
    g = list(csv.DictReader(io.StringIO(saved["raw"])))
    gg = SkyCoord([float(x["ra"]) for x in g],[float(x["dec"]) for x in g],unit="deg")
    result = []
    for ref,p in zip(sample,pos):
        d = p.separation(gg).arcsec
        candidates = []
        for i in np.argsort(d):
            if d[i]>2.5:
                continue
            x = g[i]
            en = np.array([v.arcsec for v in p.spherical_offsets_to(gg[i])])
            advanced = None
            if x["pmra"] and x["pmdec"]:
                motion = np.array([float(x["pmra"]),float(x["pmdec"])])
                advanced = (en+(2026.704-float(x["ref_epoch"]))*motion/1000).tolist()
            candidates.append(dict(id=x["source_id"],gaia_minus_moa=en.tolist(),to_2026=advanced))
        result.append(dict(moa=ref["name"],internal=ref["internal"],matches=candidates))
    return result


def alerts():
    sources, entries = [],[]
    for year in range(2011,2015):
        url = OGLE.format(year)
        data = download(BASE/f"ogle{year}.html",url)
        soup = BeautifulSoup(data,"html.parser")
        rows = []
        for tr in soup.select("tr"):
            cols = list(tr.stripped_strings)
            if len(cols)<6 or not re.fullmatch(r"\d{4}-BLG-\d+",cols[0]):
                continue
            if not re.fullmatch(r"245\d{4}\.\d+",cols[5]):
                continue
            rows.append(dict(name=cols[0],position=" ".join(cols[3:5]),peak=float(cols[5])))
        if len(rows)<500:
            raise ValueError(f"Check OGLE alert format for {year}")
        sources.append(dict(url=url,sha256=hashlib.sha256(data).hexdigest(),alerts=len(rows)))
        entries.extend(rows)
    return sources,entries


def ogle(rows):
    provenance,other = alerts()
    pos = positions(rows)
    cat = positions(other)
    potential, match, dist, _ = cat.search_around_sky(pos,2.5*u.arcsec)
    pairs = []
    for i,j in zip(potential,match):
        delta = other[j]["peak"]-rows[i]["peak"]
        if abs(delta)>5:
            continue
        en = [float(v.arcsec) for v in pos[i].spherical_offsets_to(cat[j])]
        pairs.append(dict(moa=rows[i]["name"],internal=rows[i]["internal"],ogle=other[j]["name"],
                          event_position=rows[i]["position"],ogle_position=other[j]["position"],
                          peak_difference_days=delta,ogle_minus_moa=en))
    return provenance,pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh-gaia",action="store_true")
    args = ap.parse_args()
    rows = events()
    event = next(r for r in rows if r["alert"]=="2011-BLG-274")
    stars = gaia(rows,args.refresh_gaia)
    provenance,pairs = ogle(rows)
    close = [pair for pair in pairs if pair["internal"].startswith("gb5-9-7-")]
    summary = dict(moa_sources=[dict(url=IOP.format(n),sha256=d) for n,d in DIGESTS.items()],
                   target=event,chip_events=len(rows),gaia_url=URL,bright_controls=stars,
                   ogle_sources=provenance,matched=pairs,units="arcseconds, east then north")
    for key,sample in (("chip",pairs),("subfield",close)):
        if not sample:
            continue
        xy = np.array([r["ogle_minus_moa"] for r in sample])
        med = np.median(xy,axis=0)
        summary[key] = dict(pairs=len(sample),median=med.tolist(),
                            scatter=(1.4826*np.median(abs(xy-med),axis=0)).tolist())
        counts = Counter(r["moa"] for r in sample)
        one = np.array([r["ogle_minus_moa"] for r in sample if counts[r["moa"]]==1])
        c = np.median(one,axis=0)
        summary[key]["single_alert_only"] = dict(distinct_moa=len(counts),kept=len(one),
            median=c.tolist(),scatter=(1.4826*np.median(abs(one-c),axis=0)).tolist())
        print(key,summary[key])
    print("event",event)
    print("OGLE matches for target",[r for r in pairs if r["moa"]==event["name"]])
    write(OUT/"event_astrometry.json",summary)


if __name__=="__main__":
    main()
