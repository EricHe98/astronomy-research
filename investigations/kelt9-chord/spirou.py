import numpy as np
from pathlib import Path
import tarfile,hashlib,warnings
from astropy.io import fits
from scipy import ndimage,signal
warnings.filterwarnings('ignore',category=RuntimeWarning)
C=Path('../../data/cache/k9')
c=299792.458
def spectrum(temp=10000):
    w=np.loadtxt(C/'grid53')/10
    f,b=np.loadtxt(next(C.glob(f'bosz2024_ap_t{temp}_*.gz'))).T[:2]
    k=(w>940)&(w<2500.)
    return w[k],1-f[k]/b[k]
def read(files):
    t=[]; f=[]; e=[]; ws=[]; air=[]
    for x in files:
        with fits.open(x) as h:
            q=h[3].header
            assert q['CORRBERV'] and h[3].name=='StokesI'
            t.append(q['BJDFWCEN']-2457000)
            f.append(np.array(h[3].data, float))
            e.append(np.array(h[4].data, float))
            ws.append(np.array(h[7].data, float))
            air.append(q['MEANBERV'])
    t, f,e,ws,air=map(np.array,(t,f,e,ws,air))
    return (t-1162.09128+.74055958)%1.48111916*24-.74055958*24, f,e,ws,air
def air2vac(w):
    z=(1000/w)**2
    return w*(1+1.e-8*(8342.13+2406030/(130-z)+15997/(38.9-z)))

def lines(temp=10000, cut=.02):
    w,y=spectrum(temp)
    w=air2vac(w)
    ids=signal.find_peaks(y,distance=4,prominence=cut)[0]
    bad=[1083,1083.3, 2206.24,2208.97]
    for m in [3,4,5]:
        for n in range(m+1,65):
            bad.append(1e9/10967758.34/(m**-2-n**-2))
    hood=np.min(abs(np.log(w[ids,None]/np.array(bad))),1)*c
    ok=(hood>1100)&(w[ids]>975)&(w[ids]<2420)
    ids=ids[ok]
    return w[ids],y[ids]


def stacks(t,f,e,w,temp=10000,cut=.02):
    # extract all metal lines with usable adjacent continuum and stable pixels
    lam,dep=lines(temp,cut)
    V=np.arange(-330.,331.,2.)
    W=np.nanmedian(w,axis=0)
    rows=[]
    for x,y in zip(lam,dep):
        for j,a in enumerate(W):
            if np.nanmax(a)<x*1.0009 or np.nanmin(a)>x*.9991:continue
            ind=np.where(abs((a/x-1)*c)<380)[0]
            u=(w[:,j,ind]/x-1)*c
            if not np.isfinite(u).all() or not (np.diff(u,axis=1)>0).all():continue
            h=np.array([np.searchsorted(v,V) for v in u]).clip(1,len(ind)-1)
            lo=np.take_along_axis(u,h-1,axis=1)
            hi=np.take_along_axis(u,h,axis=1)
            r=(V-lo)/(hi-lo)
            def sample(Z):
                a=Z[:,j,ind]
                return np.where((r<0)|(r>1),np.nan,np.take_along_axis(a,h-1,axis=1)*(1-r)+np.take_along_axis(a,h,axis=1)*r)
            F=sample(f)
            E=sample(e)
            sn=F/E
            clip=(sn>65)&(F>.6)&(F<1.4)
            good=(clip.all(axis=0)) & (np.nanstd(F,axis=0)<2*np.nanmedian(E,axis=0))
            if sum(good)<180 or sum(good&(abs(V)<115))<75 or sum(good&(abs(V)>165))<80: continue
            wt=np.nanmedian(sn[:,good])**2
            rows.append((x,y,j,wt,F[:,good],good))
    # highest S/N order per line
    rows=sorted(sorted({r[0]:r for r in sorted(rows,key=lambda z:z[3])}.values(),key=lambda z:z[0]),key=lambda z:z[0])
    Y=np.zeros((len(rows),len(t),len(V)))
    A=np.zeros((len(rows),len(V)))
    for k,(x,y,j,wt,F,good) in enumerate(rows):
        # residual fractional flux in common barycentric frame. Subtract line area's local affine continuum
        v=V[good]
        side=abs(v+18)>150
        S=np.stack([np.ones_like(v),v],axis=1)
        N=F/np.mean(F,axis=0)-1
        N-=np.linalg.lstsq(S[side],N[:,side].T,rcond=None)[0].T@S.T
        Y[k][:,good]=N
        A[k,good]=y*wt
    return V,Y,A,np.array([r[:4] for r in rows])
def path(t,yr,d):
    ph=t*2*np.pi/(1.48111916*24)
    lam=np.deg2rad(-87.-yr*d*.31)
    x=3.1*np.sin(ph)
    y=(.20+.0144*yr*d)*np.cos(ph)
    v=115*(x*np.cos(lam)+y*np.sin(lam))
    dist=np.hypot(x,y)
    alpha=np.clip((1.-dist)/.081,-1,1)
    area=.5+(np.arcsin(alpha)+alpha*np.sqrt(1.-alpha**2))/np.pi
    return v,area

def rotation(v, radius=115., eps=.35):
    b=np.maximum(0,1-(v/radius)**2)
    p=2*(1-eps)*np.sqrt(b)+.5*np.pi*eps*b
    return p/p.sum()

def templates(temp):
    # BOSZ surface line profile. include known stellar line blends, exclude hydrogen from discovery mask only.
    w,p=spectrum(temp)
    x=c*np.log(air2vac(w))
    xx=np.arange(np.ceil(x.min()),np.floor(x.max()))
    depth=np.interp(xx,x,p)
    return xx,signal.fftconvolve(depth,rotation(np.arange(-115,116)),'same'),signal.fftconvolve(depth,rotation(np.arange(-9,10),9.3,0.),'same')

def experiment(t,V,A,L,yr,temp=9500,dop=-18):
    # predicted fractional boost for each of 3 trajectories, profile relative to nearby stellar continuum
    xx,dc,star=templates(temp)
    z=c*np.log(L[:,0,None])+c*np.log1p(V/c)[None,:]-dop
    dc=np.interp(z,xx,dc)
    allm=[]
    for d in [1,0,-1]:
        v,g=path(t,yr,d)
        m=.0064*g[None,:,None]*(np.interp(z[:,None,:]-v[None,:,None],xx,star)-dc[:,None])/(1-dc[:,None])
        m-=m.mean(axis=1,keepdims=True)
        for k in range(len(L)):
            a=abs(V+18)>150
            good=(A[k]>0)&a
            m[k]-=np.polyval(np.polyfit(V[good],m[k][:,good].T,1)[:,:,None],V)
        allm.append(m)
    return np.array(allm)


def tracks(t,yr):
    return [path(t,yr,d) for d in [1,0,-1]]

def summary(ccf,t,V,yr,zero=-18.,sub=25,width=6.6,detrend=False):
    # area-projected gain for shadows at trial translations relative to each prediction
    shifts=np.arange(-195,196)
    records=[]
    for v,a in tracks(t,yr):
        B=np.stack([np.ones(len(t)),t],axis=1) if detrend else np.ones((len(t),1))
        k=a-B@np.linalg.lstsq(B,a,rcond=None)[0]
        residual=ccf-B@np.linalg.lstsq(B,ccf,rcond=None)[0]
        if sub:
            residual=residual-ndimage.gaussian_filter1d(residual,sub/2,axis=1)
        w=ndimage.gaussian_filter1d(residual,width/2,axis=1)
        series=np.array([np.interp(shifts+v0+zero,V,row) for v0,row in zip(v,w)])
        # subtracting the temporal mean (or trend) at fixed pixel before following a moving track
        records.append(a@series/(k@k)*1.e6)
    return np.array(records)

def mini(t,V,Y,A,L,yr):
    M=experiment(t,V,A,L,yr)
    def stack(mask):
        r=A[mask]; w=r.sum(axis=0)
        assert w.min()>0
        def mean(x):
            return (r[:,None,:]*x[mask]).sum(0)/w
        return np.stack([mean(j) for j in [Y,*M]])
    return dict(t=t,V=V,yr=yr,profiles=stack(L[:,0]>0),skip7=stack(L[:,2]!=7),L=L)


def unpack():
    source=C/'lavail.tar.gz'
    with source.open('rb') as h:
        assert hashlib.file_digest(h,'md5').hexdigest()=='36ed795f45beb3254ce824b63168a551'
    files={k:[] for k in ['2025-09-07','2026-07-03','2026-07-06']}
    with tarfile.open(source,mode='r|gz') as archive:
        for m in archive:
            path=Path(m.name)
            if not (m.isfile() and len(path.parts)==3 and path.parts[0]=='spirou' and path.name.endswith('p.fits') and path.parts[1] in files): continue
            q=C/path.name
            if not q.exists():q.write_bytes(archive.extractfile(m).read())
            assert q.stat().st_size==m.size
            files[path.parts[1]].append(q)
    return files

def reduce(files):
    from datetime import date
    for (k,p),n in zip(files.items(),[33,32,33],strict=True):
        print(k,len(p),flush=True)
        assert len(p)==len(set(p))==n
        yr=(date.fromisoformat(k)-date(2019,6,15)).days/365.25
        t,f,e,w,air=read(sorted(p))
        assert np.all(np.diff(t)>0)
        V,Y,A,L=stacks(t,f,e,w)
        print('lines',len(L), 't',t[[0,-1]],flush=True)
        data=mini(t,V,Y,A,L,yr)
        np.savez_compressed(C/(k+'.npz'),**data)
        print('complete',k,flush=True)
if __name__=='__main__':reduce(unpack())
