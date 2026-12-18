"""Verify all scheduled November files and the frozen test code before inference."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
FROZEN=['evidence/M13_NOVEMBER_TEST.md','scripts/m13_stamps.py','scripts/roman_cutout.py',
        'scripts/m13_reduce.py','scripts/m13_orbit.py','scripts/m13_validation.py']


def verify_method():
    manifest = json.loads((ROOT / 'evidence/m13_method_sha256.json').read_text())
    if set(manifest) != set(FROZEN):
        raise ValueError('Unexpected method manifest')
    for name in FROZEN:
        contents = (ROOT / name).read_bytes().replace(b'\r\n', b'\n')
        if hashlib.sha256(contents).hexdigest() != manifest[name]:
            raise ValueError(f'Changed test file: {name}')
    print(f'{len(FROZEN)} method files match the frozen test')


def main():
    verify_method()
    with (ROOT/'evidence/m13_nov_stamps.csv').open(newline='') as stream:
        expected = {r['dataset']: r for r in csv.DictReader(stream)}
    with (ROOT/'evidence/m13_inventory.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['G']=='1' and r['detector']=='WFI14' and r['optical_element']=='F146'
              and r['exposure_start_time'].startswith('2026-11') and 8<=int(r['visit_id'][13:16])<=15]
    if (len(rows) != 728 or len(expected) != 728 or
            {r['fileSetName'] for r in rows} != set(expected)):
        raise ValueError('November sample differs from the released selection')
    with (ROOT/'evidence/m13_headers.csv').open() as f:
        versions={r['dataset']:r for r in csv.DictReader(f)}
    ledger=[]
    for row in rows:
        name=row['fileSetName']; h=versions[name];p=ROOT/f'data/cache/stamps/G_97_{name}.npz'
        with np.load(p,allow_pickle=False) as a:
            m=json.loads(str(a['metadata']))
            if not (m['source_version']==h['version'] and m['header_sha256']==h['header_sha256']
                    and m['dataset']==name and abs(m['bmjd_tdb']-float(h['bmjd_tdb_G']))<1e-9):
                raise ValueError(f'Metadata mismatch for {name}')
            for key,checksum in m['cutout_sha256'].items():
                if hashlib.sha256(a[key].tobytes()).hexdigest()!=checksum:raise ValueError(f'Damaged {name}/{key}')
        ledger.append(dict(dataset=name,version=m['source_version'],stamp_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                           **{k+'_sha256':v for k,v in m['cutout_sha256'].items()},transferred_bytes=m['transferred_bytes']))
    # NPZ containers can differ by platform. Verify each uncompressed array.
    for entry in ledger:
        name = entry['dataset']
        for key in ('version', 'data_sha256', 'err_sha256', 'dq_sha256', 'dq2_sha256'):
            if entry[key] != expected[name][key]:
                raise ValueError(f'Released checksum or version mismatch: {name}/{key}')
    print(f'{len(ledger)} verified stamps, {sum(r["transferred_bytes"] for r in ledger)} bytes transferred')


if __name__=='__main__':main()
