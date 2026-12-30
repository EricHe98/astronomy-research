from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests, numpy as np
from astropy.io import fits
CACHE=Path(__file__).resolve().parents[2]/'data/cache/eclipse-drift'
TIC=dict(AA=425064757,GK=1002601703,DE=446175401,RR=219244444)
OBS={3:('2018263035959',123),4:('2018292075959',124),5:('2018319095959',125),16:('2019253231442',152),22:('2020049080258',174),23:('2020078014623',177),30:('2020266004630',195),32:('2020324010417',200),49:('2022057073128',221),50:('2022085151738',222),76:('2024058030222',271),97:('2025258001959',294)}
BENCH=['AA3','AA5','GK50']
TRAIN=['DE16','DE22','DE23','DE49','DE49f','RR3','RR4','RR5','RR30','RR30f','RR32','RR32f']
TEST=['DE76','RR97','RR97q','RR98q']
def uri(key):
    tic=TIC[key[:2]]
    sec=int(key[2:].rstrip('fq'))
    if key.endswith('q'):
        return f'mast:HLSP/qlp/s{sec:04d}/0000/0002/1924/4444/hlsp_qlp_tess_ffi_s{sec:04d}-{tic:016d}_tess_v01_llc.fits'
    stamp,p=OBS[sec]
    suffix='a_fast-lc' if key.endswith('f') else 's_lc'
    return f'mast:TESS/product/tess{stamp}-s{sec:04d}-{tic:016d}-{p:04d}-{suffix}.fits'
def get(key):
    url=uri(key)
    CACHE.mkdir(parents=True,exist_ok=True)
    path=CACHE/url.split('/')[-1]
    if not path.exists():
        r=requests.get('https://mast.stsci.edu/api/v0.1/Download/file/',params={'uri':url},timeout=100)
        r.raise_for_status()
        if not r.content.startswith(b'SIMPLE '):raise ValueError((key,r.text[:120]))
        with fits.open(__import__('io').BytesIO(r.content)) as h:
            assert len(h[1].data)>100 and h[0].header['TICID']==TIC[key[:2]]
        path.write_bytes(r.content)
    return path
def inspect(key):
    with fits.open(get(key)) as h:
        print(key,[h[0].header.get(i) for i in ['TICID','RA_OBJ','DEC_OBJ','SECTOR']], [h[1].header.get(i) for i in ['TIMESYS','BJDREFI','TIMEDEL','TIMEPIXR','CROWDSAP','TIERRELA']], len(h[1].data), h[1].data.names[:12])

def read(key):
    with fits.open(get(key)) as h:
        header=h[1].header
        d=h[1].data
        assert h[0].header['TICID']==TIC[key[:2]] and h[0].header['SECTOR']==int(key[2:].rstrip('qf'))
        assert header['TIMESYS']=='TDB' and header['BJDREFI']==2457000 and header['BJDREFF']==0 and header['TIMEPIXR']==.5
        assert abs(86400*header['TIMEDEL']-(20 if key.endswith('f') else 120))<1.e-5
        a=np.array([d[k] for k in ['TIME','SAP_FLUX','SAP_FLUX_ERR','PDCSAP_FLUX','PDCSAP_FLUX_ERR','QUALITY']],float)
    return a
