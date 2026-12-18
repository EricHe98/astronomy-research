"""Retrieve the small public reference inputs and the single full pilot frame."""
import hashlib
import json
from pathlib import Path

import requests

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data/raw'
PILOT='r0105501001001003001_0001_wfi02_f146_cal.asdf'
SOURCES={
    'visits_L.csv':'https://roman-docs.stsci.edu/files/278176851/278176859/1/1796739026385/visits_L.csv',
    'm13g-roman-zenodo.zip':'https://zenodo.org/records/25110624/files/m13g-roman-zenodo.zip?download=1',
    'm13g_gaia.tsv':requests.Request('GET','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={
        '-source':'I/355/gaiadr3','-c':'250.428975 36.489366','-c.rs':55,
        '-out':'Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,RUWE','-out.max':5000}).prepare().url,
    PILOT:f'https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/1055/L2/{PILOT}'}


def main():
    RAW.mkdir(exist_ok=True,parents=True)
    inputs={}
    for name,url in SOURCES.items():
        path=RAW/name
        if not path.exists():
            part=path.with_suffix('.part')
            with requests.get(url,stream=True,timeout=120) as response,part.open('wb') as out:
                response.raise_for_status()
                for chunk in response.iter_content(1024**2):out.write(chunk)
            part.replace(path)
        with path.open('rb') as f:
            sha=hashlib.file_digest(f,'sha256').hexdigest()
        inputs[name]=dict(url=url,bytes=path.stat().st_size,sha256=sha)
        if name.endswith('.tsv'):
            rows=[s for s in path.read_bytes().splitlines() if s[:1].isdigit()]
            inputs[name]['data_rows_sha256']=hashlib.sha256(b'\n'.join(rows)).hexdigest()
    manifest=ROOT/'evidence/m13_inputs.json'
    if manifest.exists():
        before=json.loads(manifest.read_text())
        for k in inputs:
            key='data_rows_sha256' if k.endswith('.tsv') else 'sha256'
            if inputs[k][key]!=before[k][key]:raise RuntimeError(f'Input changed: {k}')
    else:
        manifest.write_text(json.dumps(inputs,indent=2)+'\n')


if __name__=='__main__':main()
