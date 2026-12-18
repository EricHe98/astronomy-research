"""Inventory detector footprints at the two M13 radio positions from MAST."""
from pathlib import Path
import csv
import json

import numpy as np
from astropy.coordinates import SkyCoord
from astroquery.mast import MastMissions
from astropy import units as u


ROOT = Path(__file__).resolve().parents[1]


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def contains(region, target):
    words = region.split()
    if words[:2] != ['POLYGON', 'ICRS']:
        raise ValueError(region)
    xy = np.array(words[2:], dtype=float).reshape(-1, 2)
    # Sides of great circles bounding a convex detector polygon.
    corners = SkyCoord(*xy.T, unit='deg').cartesian.xyz.value.T
    normals = np.cross(corners, np.roll(corners, -1, axis=0))
    signs = normals @ target.cartesian.xyz.value
    return bool(np.all(signs >= 0) or np.all(signs <= 0))


def main():
    visits = {r['visit_id'] for r in read_csv(ROOT / 'data/raw/visits_L.csv')}
    seeds = read_csv(ROOT / 'seeds/m13.csv')
    mission = MastMissions(mission='roman_wfi')
    cols = ['program','visit_id','optical_element','exposure_type','detector',
            'productLevel','exposure_time','exposure_start_time','exposure_end_time']
    selected = {}
    counts = {}
    for seed in seeds:
        label = seed['object'][-1]
        pos = SkyCoord(seed['ra_j2000_hms'], seed['dec_j2000_dms'], unit=(u.hourangle,u.deg))
        records = mission.query_region(pos, radius=1*u.arcsec, program=1055,
                                       select_cols=cols, limit=10000)
        counts[label] = {'returned': len(records)}
        if len(records) == 10000:
            raise RuntimeError('possible truncation')
        for row in records:
            name = str(row['fileSetName'])
            vid = str(row['visit_id'])
            if (vid not in visits or '2' not in str(row['productLevel']).split(', ')
                    or not name.startswith('r01055') or not contains(str(row['s_region']),pos)):
                continue
            entry = selected.setdefault(name, {k:str(row[k]) for k in records.colnames})
            entry[label] = 1
        counts[label]['detector_footprints_with_L2'] = sum(bool(v.get(label)) for v in selected.values())
    if not selected:
        raise RuntimeError(f'No selected footprints: {counts}')
    path = ROOT / 'evidence/m13_inventory.csv'
    with path.open('w', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=[*records.colnames,'G','E'])
        writer.writeheader()
        writer.writerows(selected[k] for k in sorted(selected))
    print(json.dumps(counts,indent=2))
    (ROOT/'evidence/m13_selection.json').write_text(json.dumps(counts,indent=2)+'\n')


def product_manifest():
    datasets = [r['fileSetName'] for r in read_csv(ROOT/'evidence/m13_inventory.csv')]
    mission = MastMissions(mission='roman_wfi')
    products = mission.get_product_list(datasets,batch_size=50)
    fields = ['dataset','filename','jdaviz_uri','access','size','calibration_software_version',
              'crds_context_used','crds_software_version','product_key']
    chosen = {}
    for row in products:
        name = str(row['dataset'])
        if str(row['filename']) != name+'_cal.asdf' or str(row['access']) != 'PUBLIC':
            continue
        product={key:str(row[key]) for key in fields}
        if name in chosen and product != chosen[name]:
            raise ValueError(f'Multiple versions for {name}')
        chosen[name]=product
    missing=set(datasets)-set(chosen)
    if missing:
        raise ValueError(f'Missing public L2 products: {len(missing)}')
    with (ROOT/'evidence/m13_products.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        w.writerows(chosen[k] for k in sorted(chosen))


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--products',action='store_true')
    if parser.parse_args().products:
        product_manifest()
    else:
        main()
