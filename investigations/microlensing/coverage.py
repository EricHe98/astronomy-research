"""Query public WFI footprints at the 20 Henderson et al. event positions and one control."""
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path

from astropy import units as u
from astropy.coordinates import SkyCoord
from astroquery.mast import MastMissions

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "evidence"
SOURCES = {
    "H": "https://arxiv.org/html/1403.3092v1#S2.T1",
    "S": "https://doi.org/10.1088/0004-637X/746/2/127",
    "B": "https://doi.org/10.1088/0004-637X/764/1/64",
    "V": "https://doi.org/10.3847/1538-3881/ad9b0f",
    "C": "https://arxiv.org/pdf/1111.4032",
    "N": ("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?"
          "query=select+distinct+hostname,ra,dec+from+ps+where+hostname+like+%27MOA%25%27&format=csv"),
}

# Henderson et al., Table 6, central values in mas/yr only. Coordinates from
# their Table 1 (H), original papers, NASA PS host rows (N) or OGLE alerts (O).
# The final row is a separately selected control, excluded from sample counts.
EVENTS = [
    ("OGLE-2004-BLG-035",7.9,"17:48:43.16","-35:57:45.9","O"),
    ("OGLE-2004-BLG-368",9.7,"17:56:14.91","-29:36:54.2","H"),
    ("OGLE-2004-BLG-482",16.,"17:57:30.60","-30:51:30.1","O"),
    ("OGLE-2005-BLG-169",8.4,"18:06:05.32","-30:43:57.5","O"),
    ("MOA-2005-BLG-36",8.8,"17:57:23.71","-27:27:54.1","H"),
    ("OGLE-2006-BLG-277",13.,"18:01:14.84","-27:48:36.2","O"),
    ("MOA-2007-BLG-146",10.2,"18:14:47.72","-27:57:26.9","S"),
    ("OGLE-2007-BLG-224",48.,"18:05:41.05","-28:45:36.2","O"),
    ("MOA-2007-BLG-400",8.2,272.4249167,-29.2241528,"N"),
    ("MOA-2010-BLG-477",10.3,271.531006,-31.4544773,"N"),
    ("MOA-2010-BLG-546",8.4,"17:59:57.69","-31:35:32.5","S"),
    ("MOA-2011-BLG-040",8.04,"17:54:00.02","-29:06:05.70","B"),
    ("OGLE-2011-BLG-0417",9.66,"17:34:33.12","-27:06:39.3","O"),
    ("MOA-2011-BLG-262",19.6,"18:00:23.48","-31:14:42.9","V"),
    ("MOA-2011-BLG-274",11.2,"17:54:42.34","-28:54:59.26","C"),
    ("OGLE-2012-BLG-0211",12.,"18:10:10.96","-25:01:40.2","H"),
    ("OGLE-2012-BLG-0456",12.,"17:54:46.69","-28:59:51.9","H"),
    ("MOA-2012-BLG-532",9.1,"17:58:41.13","-30:02:11.8","H"),
    ("MOA-2013-BLG-029",8.4,"17:55:41.06","-30:40:29.3","H"),
    ("MOA-2013-BLG-220",12.5,270.985417,-29.5447222,"N"),
    ("OGLE-2012-BLG-0563",None,"18:05:57.72","-27:42:43.2","O"),
]
COLUMNS = ["program","detector","optical_element","exposure_start_time","exposure_type","productLevel"]
RADIUS = 3
LIMIT = 12000


def target(event):
    name, motion, ra, dec, code = event
    sky = SkyCoord(ra,dec,unit=("hourangle","deg") if isinstance(ra,str) else "deg")
    if code == "O":
        _,year,_,num = name.split("-")
        phase = 3 if int(year) < 2010 else 4
        url = f"https://ogle.astrouw.edu.pl/ogle{phase}/ews/{year}/blg-{num}.html"
    else:
        url = SOURCES[code]
    return dict(name=name, role="control" if motion is None else "sample",
                ra_deg=sky.ra.deg, dec_deg=sky.dec.deg, coordinate_reference=url,
                nominal_mu_mas_yr=motion)


def screen(event, archive):
    t = target(event)
    rows = archive.query_region(SkyCoord(t["ra_deg"],t["dec_deg"],unit="deg"),
                                radius=RADIUS*u.arcsec,select_cols=COLUMNS,limit=LIMIT)
    if len(rows) >= LIMIT:
        raise RuntimeError(f"Truncated results at {t['name']}")
    frames = []
    for row in rows:
        if str(row["exposure_type"]) == "WFI_IMAGE" and "2" in str(row["productLevel"]).split(", "):
            frames.append({c:str(row[c]) for c in ["fileSetName","program","detector",
                                                    "optical_element","exposure_start_time"]})
    if len({f["fileSetName"] for f in frames}) != len(frames):
        raise ValueError("Duplicate individual frames")
    frames.sort(key=lambda f:f["fileSetName"])
    counts = dict(sorted(Counter(f["optical_element"] for f in frames).items()))
    print(t["name"], len(rows), len(frames), counts, flush=True)
    return dict(**t, rows=len(rows), science_l2=len(frames), bands=counts, frames=frames)


def main():
    archive = MastMissions(mission="roman_wfi")
    events = [screen(event, archive) for event in EVENTS]
    if not any(e["science_l2"] for e in events):
        raise ValueError("Empty search, check the mission API and product selection")
    result = dict(queried_utc=datetime.now(timezone.utc).date().isoformat(),
                  sample="https://arxiv.org/pdf/1403.3092#page=10", mission="roman_wfi",
                  radius_arcsec=RADIUS, columns=COLUMNS, limit=LIMIT, events=events)
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"coverage.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
