"""Relative ephemeris from spacecraft (Webb) or geocentric (Hubble) light-time vectors. UTC reception, TDB emission."""
from obtain import *
from astropy.utils import iers
iers.conf.auto_download=False
AU=149597870.7
C0=299792.458
ARC=206264.806247
def unit(x): return x/np.linalg.norm(x,axis=-1,keepdims=True)
def basis(v):
 z=unit(v)
 i=unit(np.cross([0.,0.,1.],z))
 return np.array([i,np.cross(z,i)])
def query(code,tt,label):
 f=C/f'geo-{label}-{code}.txt'
 if not f.exists():
  q=dict(format="text",COMMAND=str(code),OBJ_DATA="YES",MAKE_EPHEM="YES",EPHEM_TYPE="VECTORS",VEC_TABLE=2,REF_PLANE="FRAME",REF_SYSTEM="ICRF",VEC_CORR="LT",CENTER="@-170" if label==1658 else "@399",OUT_UNITS="KM-S",CSV_FORMAT="YES",TLIST="\n".join(f"'{v:.9f}'" for v in tt))
  for i in range(4):
   try:
    r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=q,timeout=60)
    r.raise_for_status()
    if '$$SOE' not in r.text:raise ValueError(r.text[:500])
    f.parent.mkdir(parents=True,exist_ok=True)
    f.write_text(r.text,encoding='utf8');break
   except Exception:
    if i==3:raise
    time.sleep(3+i)
  time.sleep(1)
 s=f.read_text(encoding='utf8').split('$$SOE')[1].split('$$EOE')[0]
 a=np.loadtxt(io.StringIO(s),delimiter=',',usecols=[0,2,3,4,5,6,7],ndmin=2)
 assert len(a)==len(tt) and np.max(abs(a[:,0]-tt))<1.e-7
 return a[:,1:]
def geometry(proposal):
 rows=list_of([proposal])
 utc=np.array([float(r['start_mjd'])+.5*float(r['seconds'])/86400 for r in rows])
 jd=Time(utc,format='mjd',scale='utc').tdb.jd
 grp=np.arange(len(jd)) if proposal==1658 else np.cumsum(np.diff(jd,prepend=jd[0])>.024)
 t=np.array([np.mean(jd[grp==g]) for g in np.unique(grp)])
 dt=(jd-t[grp])*86400
 assert np.max(abs(dt))<2600
 def pos(code):
  v=query(code,t,proposal)[grp]
  return v[:,:3]+dt[:,None]*v[:,3:]
 pl=pos(999)
 sun=pos(10)
 vec=pl-sun
 dist=np.linalg.norm(pl,axis=1)
 r=np.linalg.norm(vec,axis=1)
 em=jd-2400000.5-dist/C0/86400
 angle=np.rad2deg(np.arccos((unit(pl)*unit(vec)).sum(1)))
 def off(v):return np.array([basis(p)@(x-p)/(unit(p)@x)*ARC for p,x in zip(pl,v)])
 return {obs['root']:b for obs,b in zip(rows,np.column_stack([em,dist/AU,r/AU,angle,-unit(pl),-unit(vec),off(pos(901)),off(pos(902)),off(pos(903)),grp]))}
