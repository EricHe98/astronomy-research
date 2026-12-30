"""Archive photometry and independent RVS check."""
import numpy as np
from obtain import C,stars,get
from concurrent.futures import ThreadPoolExecutor
KIC=6449358
SECTORS=[14,15,40,41,54,55,74,75,81,82]
KEPLER="2009131105131 2009166043257 2009259160929 2009350155506 2010078095331 2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711 2013131215648".split()
def light(s):
 from astropy.io import fits
 if s<0:
    key=f"mast:Kepler/url/missions/kepler/lightcurves/0064/006449358/kplr006449358-{KEPLER[-s-1]}_llc.fits"
 else:
    v=2 if s in (74,75) else 1
    key=f"mast:HLSP/qlp/s{s:04d}/0000/0001/3843/0438/hlsp_qlp_tess_ffi_s{s:04d}-0000000138430438_tess_v0{v}_llc.fits"
 p=get("https://mast.stsci.edu/api/v0.1/Download/file/?uri="+key)
 with fits.open(p) as h:
    a=h[0].header;b=h[1].header
    assert b["TIMESYS"].strip().upper()=="TDB"
    assert int(a["KEPLERID"if s<0 else "TICID"])==(KIC if s<0 else 138430438)
    print(s,len(h[1].data),b['BJDREFI'],b.get('TIMEDEL'),b.get('CROWDSAP'),flush=True)
    return p
def rv(spec=False):
 import gzip,zipfile,io,pandas as pd,requests
 src=stars().loc[KIC].Gaia
 params=dict(RETRIEVAL_TYPE="EPOCH_SPECTRUM_RVS" if spec else "EPOCH_PARAMETERS_RVS_SINGLE",ID=src,RELEASE="Gaia DR4",FORMAT="csv",DATA_STRUCTURE="DATAMODEL_GAIA",VALID_DATA="false")
 r=requests.get("https://gea.esac.esa.int/data-server/data",params=params,timeout=120)
 r.raise_for_status()
 b=r.content
 if b.startswith(b"PK"):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=[k for k in z.namelist() if k.endswith((".csv",".csv.gz"))];assert len(names)==1
        b=z.read(names[0])
 if b.startswith(b"\x1f\x8b"):b=gzip.decompress(b)
 d=pd.read_csv(io.BytesIO(b),dtype=str)
 assert set(d.source_id)=={src}
 d.to_csv(C/('spectrum.csv' if spec else 'rvs.csv'),index=False)
 print(d.shape,d.columns.tolist(),d.head(1).to_string(index=False)[:800])
def fetch(mission):
 with ThreadPoolExecutor(3) as p:
    list(p.map(light,range(-1,-19,-1) if mission=="Kepler" else SECTORS))

def bands():
 from astropy.io.votable import parse_single_table
 import requests
 out={}
 for flag,id in [('K','Kepler/Kepler.K'),('T','TESS/TESS.Red')]:
    f=C/(flag+'.xml')
    if not f.exists():
        r=requests.get("https://svo2.cab.inta-csic.es/theory/fps/fps.php",params={'ID':id},timeout=35)
        r.raise_for_status()
        assert 'Transmission' in r.text
        f.write_bytes(r.content)
    a=parse_single_table(f).to_table()
    out[flag]=np.array([a['Wavelength'],a['Transmission']])
 return out
def sed():
 from extract import surface,CK
 b=bands()
 models={}
 for t,g in [(3300,5),(3700,4.5),(3900,4.5),(4200,4.5),(4500,4.5),(4800,4.5),(5200,4.5),(5500,4.5),(5800,4.5),(6200,4),(6600,4)]:
    z,f=surface(t,g)
    w=np.exp(z/CK)
    k=(w>3100)&(w<11700)
    w,f=w[k],f[k]
    def flux(v):
        return [np.trapezoid(np.interp(w/(1+v/CK),w,f)*w*np.interp(w,x,y,left=0,right=0),w)/(1+v/CK)**5 for x,y in b.values()]
    r=np.array(flux(0))
    db=(np.array(flux(-80))-flux(80))/r*(CK/160.)
    models[t]=np.r_[r,db]
 return models
def raw(sector):
 from astropy.io import fits
 path=next(C.glob(f"kplr006449358-{KEPLER[-sector-1]}_llc.fits" if sector<0 else f"hlsp_qlp_tess_ffi_s{sector:04d}*fits"))
 with fits.open(path) as h:
    d=h[1].data
    t=d['TIME'].astype(float)+h[1].header["BJDREFI"]-2454833
    if sector<0:
        y=d['SAP_FLUX'].astype(float);z=d['PDCSAP_FLUX'].astype(float)
        good=d['SAP_QUALITY']==0
    else:
        y=d['SAP_FLUX'].astype(float);z=d['KSPSAP_FLUX'].astype(float)
        good=d['QUALITY']==0
    k=good&np.isfinite(t+y+z)&(y>0)&(z>0)
    return np.c_[t[k],y[k],z[k]]
def events(s):
 t,y,z=raw(s).T
 star=stars().loc[KIC]
 n=np.rint(2*(t-star.epoch)/star.period).astype(int)
 # Primary and secondary centers, before any empirical timing shift.
 tau=24*(t-star.epoch-star.period*(n/2+(n%2)*2*star.ecw/np.pi))
 result=[]
 for h in np.unique(n):
    k=(n==h)&(abs(tau)<10)
    x=tau[k]
    if (x< -4.2).sum()<5 or (x>4.2).sum()<5:continue
    cols=[]
    for a in [y[k],z[k]]:
        base=abs(x)>4.2
        for _ in range(3):
            p=np.polyfit(x[base],a[base],1)
            loss=1-a/np.polyval(p,x)
            base&=abs(loss)<max(5*np.median(abs(loss[base]))/.6745,.0005)
        cols.append(loss)
    result.append(np.c_[np.tile([s,h],(len(x),1)),x,*cols])
 return np.vstack(result)
def depth(data):
 s,n,t,f,g=data.T
 for j in (0,1):
    a=data[(n%2==j)&(abs(t)<.9)]
    print(j,len(a),np.round(np.percentile(a[:,3:]*1000,[16,50,84],axis=0).ravel(),3))
