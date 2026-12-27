"""David Jones's binary central-star catalogue, fetched as a page.

There's no machine-readable download and no licence, so the committed data
keeps only what the crossmatch used, with the fetch hash recorded. Cite
Jones & Boffin (2017) and Boffin & Jones (2019), as the page asks. Tables
are keyed by position because the HTML ids repeat, and a real parser keeps
commented-out rows with discarded periods from reappearing.
"""

import hashlib
import io
import re

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from archive import fetch

URL = "https://www.drdjones.net/bcspn/"
TABLES = ["post-CE", "extragalactic", "composite", "pre-PN", "long period",
          "IR excess", "visual", "possible PN", "possible triples",
          "unlikely trinaries", "non-detections"]


def _period(value):
    text = str(value).strip().lstrip("~≈")
    m = re.match(r"^([0-9.]+)", text)
    return float(m.group(1)) if m and text not in ("–", "-", "") else np.nan


def catalogue():
    raw = fetch(URL, "jones", check=b"binary")
    tables = pd.read_html(io.StringIO(raw.decode("utf-8", "replace")))
    rows = []
    for i, table in enumerate(tables):
        table.columns = [str(c).strip() for c in table.columns]
        if "PN" not in table.columns:
            continue
        for _, r in table.iterrows():
            name = str(r["PN"]).strip()
            if not name or name == "nan":
                continue
            flag = ""
            while name.startswith("*"):
                flag, name = flag + "*", name[1:].strip()
            period = np.nan
            for col in ("Orbital period (days)", "Period (days)"):
                if col in table.columns:
                    period = _period(r[col])
                    break
            ra = dec = np.nan
            try:
                c = SkyCoord(f"{r['RA']} {r['Dec']}", unit=(u.hourangle, u.deg))
                ra, dec = float(c.ra.deg), float(c.dec.deg)
            except Exception:
                pass
            rows.append(dict(table=TABLES[i] if i < len(TABLES) else str(i),
                             name=name, flag=flag, ra=ra, dec=dec, period=period,
                             refs=str(r.get("References", ""))[:200]))
    d = pd.DataFrame(rows)
    return d, dict(url=URL, sha256=hashlib.sha256(raw).hexdigest(),
                   rows=len(d), tables=len(tables))


def normalize(name):
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def match(sample, jones, radius_arcsec=30.0):
    """Name first, then position. Name collisions like M 3-4 / M 3-42 die here.

    A positional match still needs the names to be compatible or the nebula
    to be the only Jones entry nearby, since crowded fields put unrelated
    nebulae within half an arcminute of each other.
    """
    by_name = {}
    for _, r in jones.iterrows():
        by_name.setdefault(normalize(r["name"]), []).append(r)
    out = {}
    coords = jones.dropna(subset=["ra", "dec"])
    for s in sample.itertuples():
        hits = []
        for cand in (getattr(s, "name", None), getattr(s, "name_gs", None),
                     getattr(s, "png", None)):
            hits += by_name.get(normalize(cand), []) if isinstance(cand, str) else []
        if not hits and np.isfinite(s.ra_cat):
            sep = np.hypot((coords.ra - s.ra_cat) * np.cos(np.radians(s.dec_cat)),
                           coords.dec - s.dec_cat) * 3600
            near = coords[sep < radius_arcsec]
            if len(near) == 1:
                hits = [near.iloc[0]]
        if hits:
            seen, unique = set(), []
            for h in hits:
                key = (h["table"], h["name"])
                if key not in seen:
                    seen.add(key)
                    unique.append(h)
            out[s.edr3] = unique
    return out
