"""Fetch public K2, Gaia and (only on request) TESS observations."""
from pathlib import Path
import io, gzip, time, zipfile, hashlib
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

C=Path(__file__).resolve().parents[2]/'data/cache/turning-triple'
TARGET='6243302076522733056'
MAST='https://archive.stsci.edu/missions/'
FILES={'k2':'k2/lightcurves/c2/204500000/06000/ktwo204506777-c02_slc.fits',
'tess':'tess/tid/s0091/0000/0000/4879/6694/tess2025099153000-s0091-0000000048796694-0288-s_lc.fits'}
GAIA={'rv':'EPOCH_PARAMETERS_RVS_SINGLE','sky':'EPOCH_ASTROMETRY','flux':'EPOCH_PHOTOMETRY'}

def raw(key):
    C.mkdir(parents=True,exist_ok=True)
    f=C/key
    if not f.exists():
        if key in FILES:
            url=MAST+FILES[key]
            params={}
        else:
            url='https://gea.esac.esa.int/data-server/data'
            params=dict(RETRIEVAL_TYPE=GAIA[key],ID=TARGET,RELEASE='Gaia DR4',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA',VALID_DATA='false')
        for i in range(9):
            try:
                r=requests.get(url,params=params,timeout=(18,80))
                r.raise_for_status()
                b=r.content
                if key in FILES:
                    with fits.open(io.BytesIO(b)) as h:
                        assert len(h[1].data)>1000
                else:
                    gaia(b)
                f.write_bytes(b)
                break
            except Exception as err:
                if i==8:raise
                print(key,i,str(err)[:95],flush=True)
                time.sleep(3)
    return f.read_bytes()

def gaia(b):
    if b.startswith(b'PK'):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            items=[z.read(n) for n in z.namelist() if n.endswith(('.csv','.csv.gz'))]
    else:items=[b]
    d=pd.concat([pd.read_csv(io.BytesIO(gzip.decompress(x) if x.startswith(b'\x1f\x8b') else x),dtype={'source_id':str,'transit_id':str}) for x in items],ignore_index=True)
    assert set(d.source_id)=={TARGET} and d.transit_id.is_unique
    return d

def phot(key):
    with fits.open(io.BytesIO(raw(key))) as h:
        assert h[1].header['TIMESYS']=='TDB'
        k=key=='k2'
        assert h[0].header['KEPLERID' if k else 'TICID']==(204506777 if k else 48796694)
        d=h[1].data
        t=d['TIME']+(h[1].header['BJDREFI']-2454833)
        f=d['SAP_FLUX'].astype(float)
        q=d['SAP_QUALITY' if k else 'QUALITY']
        good=np.isfinite(t+f)&(f>0)&(q==0)
        a=f[good]/np.median(f[good])
        print(key,len(t),good.sum(),t[good][[0,-1]],np.min(a))
        return np.c_[t[good],a]

def tdb(t):
    from astropy.time import Time
    return Time(2455197.5,t,format="jd",scale="tcb").tdb.jd-2454833

def mission():
    v=gaia(raw('rv')).sort_values('obs_time_rv')
    assert v.rv_validity_flag.all() and np.isfinite(v.radial_velocity).all()
    g=gaia(raw('flux')).sort_values('g_obs_time')
    d=gaia(raw('sky'))
    def vector(s):
        return np.fromstring(s.strip('()'),sep=',')[1:] # skip Sky Mapper
    out=[]
    for r in d.itertuples():
        t=vector(r.obs_time_tcb)
        a=vector(r.scan_pos_angle)
        y=vector(r.centroid_pos_al)
        e=vector(r.centroid_pos_error_al)
        used=np.array([b.strip()=='true' for b in r.used_by_agis_al.strip('()').split(',')[1:]])
        m=np.isfinite(t+a+y+e)&(e>0)
        if m.sum()<3:continue
        med=np.median(y[m])
        unc=1.253*max(np.median(e[m]),1.483*np.median(abs(y[m]-med)))/np.sqrt(m.sum())
        out.append([tdb((np.median(t[m])+r.obs_time_bary_corr)/86400e9),np.deg2rad(np.median(a[m])),r.parallax_factor_al,med,unc,m.sum(),np.median(y[used&m]) if (used&m).sum()>=3 else np.nan,r.blended or r.multipeak,r.g_mag])
    return dict(rv=np.c_[tdb(v.obs_time_rv.values),v.radial_velocity,v.radial_velocity_error,v.vbroad],sky=np.array(sorted(out)),g=np.c_[tdb(g.g_obs_time.values),g.g_mag,g.bp_mag,g.rp_mag])

def record(tess=False):
    d=mission()
    d['k']=phot('k2')
    if tess:d['tess']=phot('tess')
    for name in [*GAIA,'k2']+(['tess'] if tess else []):
        print(name,hashlib.sha256(raw(name)).hexdigest())
    np.savez_compressed(Path(__file__).with_name('readings.npz'),**d)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--tess',action='store_true')
    record(parser.parse_args().tess)
