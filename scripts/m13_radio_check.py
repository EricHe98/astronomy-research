"""Audit the published ephemerides against the ATNF catalog snapshot."""
import csv
import hashlib
import json
import tarfile

import requests
from m13_stamps import ROOT


def main():
    url='https://www.atnf.csiro.au/research/pulsar/psrcat/downloads/psrcat_pkg.tar.gz'
    path=ROOT/'data/raw/psrcat_pkg.tar.gz'
    if not path.exists():
        r=requests.get(url,timeout=90);r.raise_for_status();path.write_bytes(r.content)
    with tarfile.open(path) as archive:
        t=archive.extractfile('psrcat_tar/psrcat.db').read().decode('utf8',errors='replace')
    rows=list(csv.DictReader((ROOT/'seeds/m13.csv').read_text().splitlines())); fields={}
    for r in rows:
        name=r['object'].split()[-1]
        block=next(b for b in t.split('@') if name in b)
        pars={v[0]:v[1:] for l in block.splitlines() if len(v:=l.split())>=2}
        epoch='T0' if r['epoch_type']=='T0' else 'TASC'
        for p,seed in [('RAJ','ra_j2000_hms'),('DECJ','dec_j2000_dms'),('BINARY','orbital_model')]:
            assert pars[p][0]==r[seed]
        for p,seed in [('PB','period_days'),(epoch,'epoch_mjd')]:assert float(pars[p][0])==float(r[seed])
        p=float(r['period_days']);tref=float(r['epoch_mjd']); last=61350.
        def sigma(key):
            v,err=pars[key][:2];return float(err)*10**(-len(v.split('.')[1]))
        # Triangle inequality also covers unknown covariance between epoch and period.
        formal=sigma(epoch)/p+abs(last-tref)*sigma('PB')/p**2
        fields[name]=dict(parameters={k:pars[k] for k in ['RAJ','DECJ','BINARY','POSEPOCH','PB',epoch]},
                          max_formal_phase_sd_by_mjd_61350=formal)
    out=dict(url=url,archive_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),catalogue=t.splitlines()[0],pulsars=fields)
    (ROOT/'evidence/m13_radio_check.json').write_text(json.dumps(out,indent=2)+'\n');print(fields)


if __name__=='__main__':main()
