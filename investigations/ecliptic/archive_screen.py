"""Inventory additional dates near the original NMSR08 field, at a fixed sky position."""
from collections import Counter, defaultdict
from datetime import datetime, timezone

import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.mast import MastMissions, Observations

from inventory import OUT, save


CENTER = (303.44231, -19.83743)
ROMAN_RADIUS = 0.20
MULTI_RADIUS = 0.15
LIMIT = 12000
COLUMNS = ["program", "visit_id", "detector", "optical_element", "exposure_start_time",
           "exposure_type", "productLevel", "exposure_time"]


def main():
    pos = SkyCoord(*CENTER, unit="deg")
    rows = MastMissions(mission="roman_wfi").query_region(
        pos, radius=ROMAN_RADIUS*u.deg, select_cols=COLUMNS, limit=LIMIT)
    if len(rows) >= LIMIT or not len(rows):
        raise RuntimeError("Check Roman result size before interpreting this query")
    groups = defaultdict(list)
    fields = ["program", "exposure_type", "optical_element", "productLevel"]
    for row in rows:
        groups[tuple(str(row[k]) for k in fields)].append(str(row["exposure_start_time"]))
    summary = []
    for key, times in sorted(groups.items()):
        valid = sorted(t for t in times if t != "--")
        summary.append(dict(zip(fields, key), rows=len(times), start_times_missing=len(times)-len(valid),
                            first_start=valid[0] if valid else None, last_start=valid[-1] if valid else None))
    other = Observations.query_region(pos, radius=MULTI_RADIUS*u.deg)
    counts = Counter((str(r["obs_collection"]), str(r["instrument_name"])) for r in other)
    result = dict(queried_utc=datetime.now(timezone.utc).date().isoformat(),
                  scope="Fixed ICRS field only. Counts are archive rows, not independent exposures.",
                  center_deg=CENTER, roman_wfi=dict(radius_deg=ROMAN_RADIUS, limit=LIMIT,
                  columns=COLUMNS, rows=len(rows), groups=summary),
                  mast_observations=dict(radius_deg=MULTI_RADIUS, rows=len(other),
                  groups=[dict(collection=k[0], instrument=k[1], rows=n) for k,n in sorted(counts.items())]))
    save(OUT / "archive_screen.json", result)
    print(len(rows), "Roman archive rows and", len(other), "multi-mission archive rows")


if __name__ == "__main__":
    main()
