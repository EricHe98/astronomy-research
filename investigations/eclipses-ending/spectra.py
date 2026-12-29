"""Independent line-separation check, APOGEE DR17, KIC 5731312."""
from obtain import CACHE, fits, np, requests, hashlib
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate
from scipy.optimize import least_squares

NAME="apStar-dr17-2M19530043+4054127.fits"
URL="https://data.sdss.org/sas/dr17/apogee/spectro/redux/dr17/stars/apo25m/K19_076+07_btx/"+NAME
STEP=299792.458*np.log(10)*6e-6
GRID=np.arange(-62,63)*STEP
SEGMENTS=((250,3290),(3590,6100),(6340,8350))

def read(apo):
    p=CACHE/"K19_076+07_btx.fits"
    if not p.exists():
        response=requests.get(URL,timeout=120)
        response.raise_for_status()
        assert response.content.startswith(b"SIMPLE")
        p.write_bytes(response.content)
    with fits.open(p) as h:
        assert h[0].header["OBJID"]=="2M19530043+4054127"
        assert h[0].header["NVISITS"]==len(apo)==19
        assert h[0].header["CDELT1"]==6e-6
        d=h[9].data
        np.testing.assert_allclose(d["jd"],apo[:,7],atol=0.00051,rtol=0)
        np.testing.assert_allclose(d["vhelio"],apo[:,1],atol=0.00051)
        # Pipeline correlations use a velocity axis in the barycentric frame.
        ccf=np.array([np.interp(GRID+v,x,y) for v,x,y in zip(d["vhelio"],d["x_ccf"],d["ccf"])])
        # The individual visit spectra in apStar have already been shifted to
        # the adopted primary rest frame. Do not apply the RV a second time.
        raw=h[1].data[2:]
        e=h[2].data[2:]
        good=(h[3].data[2:]==0)&np.isfinite(raw+e)&(e>0)&(raw>0)&(raw>8*e)
        out=[]
        for lo,hi in SEGMENTS:
            a=raw[:,lo:hi]
            use=good[:,lo:hi]
            assert np.all(use.mean(axis=1)>.25)
            kernel=lambda f:gaussian_filter1d(f,16,axis=1)
            mu=kernel(np.where(use,a,0))/np.maximum(kernel(use.astype(float)),1.e-6)
            f=np.clip(1-a/np.maximum(mu,1.e-6),-.25,.5)
            out.append((np.where(use,f,0),use))
        return ccf,out,hashlib.sha256(p.read_bytes()).hexdigest()

def banks(data):
    result=[]
    for f,good in data:
        curves=[]
        for i,y in enumerate(f):
            use=good.copy()
            use[i]=False
            # Leave the visit out of its template and count pixels at each lag.
            x=np.sum(f*use,axis=0)/np.maximum(use.sum(axis=0),1)
            mask=use.sum(axis=0)>=8
            def lag(a,b):
                return correlate(a,b,mode='full',method="fft")[len(b)-63:len(b)+62]
            norm=lag(good[i].astype(float),x*x*mask)
            curves.append(lag(y,x*mask)/norm)
        result.append(curves)
    return np.array(result)

def gaussian(x,v,w):
    return np.exp(-.5*((x-v)/w)**2)

def split(y):
    # Search BOTH signs without providing phase, systemic velocity or mass ratio.
    g=GRID
    p=y/np.max(y[abs(g)<15])
    ref=np.median(p[abs(g)>200])
    core=(abs(g)<24)
    def single(b):
        return b[0]+b[1]*gaussian(g,b[2],b[3])
    first=least_squares(lambda b:(p-single(b))[core],[ref,1,0.,10],
                       bounds=([-.4,.5,-12,4],[.4,1.5,12,26]))
    assert first.success
    eligible=(abs(g)>45)&(abs(g)<216)
    start=g[eligible][np.argmax((p-single(first.x))[eligible])]
    def residual(b):
        return p-single(b)-b[4]*gaussian(g,b[5],b[6])
    lo,hi=(-220,-40) if start<0 else (40,220)
    res=least_squares(residual,[*first.x,.2,start,11],
        bounds=([-.4,.5,-12,4,0,lo,5],[.4,1.5,12,26,.8,hi,25]))
    assert res.success
    b=res.x
    return [b[2],b[5]-b[2],b[4]/b[1],b[6],np.std(res.fun)]

def measure(ccf,lines):
    return np.array([[split(y) for y in bank] for bank in (ccf,lines.mean(axis=0),*lines)])

def results(apo,rv,ccf,lines,show=False):
    m=measure(ccf,lines)
    sep0=-rv[:,0]*(1+1/.665)
    # Select on the PREDICTED separation, before any height or sign selection.
    ok=abs(sep0)>60
    if show:
        print("JD, prediction, pipeline separation, height, profile separation and height, independent wavelength ranges")
        print(np.c_[apo[:,0],sep0,m[0,:,1:3],m[1,:,1:3],m[2:,:,1].T].round(2))
    return m,ok

# Pairwise residual correlation. All 171 pairs are retained. No use of the
# predicted velocity when identifying lines or forming these lag profiles.
def residuals(f,use):
    ref=f.sum(axis=0)/np.maximum(use.sum(axis=0),1)
    weight=(use.sum(axis=0)>=8)*use
    ratio=(f@ref)/(weight@(ref**2))
    return weight*(f-ratio[:,None]*ref),weight

def pairs(data):
    out=[]
    ii,jj=np.triu_indices(19,1)
    for f,use in data:
        res,w=residuals(f,use)
        rows=[]
        for i,j in zip(ii,jj):
            def lag(a,b):
                return correlate(a,b,mode='full',method='fft')[len(b)-110:len(b)+109]
            den=np.sqrt(lag(res[i]**2,w[j].astype(float))*lag(w[i].astype(float),res[j]**2))
            assert np.min(den)>0
            rows.append(lag(res[i],res[j])/den)
        out.append(rows)
    return np.array(out)

def scorepairs(p,shift):
    ii,jj=np.triu_indices(19,1)
    u=109+(shift[...,ii]-shift[...,jj])/STEP
    assert u.min()>=0 and u.max()<218
    m=u.astype(int)
    t=np.arange(len(ii))
    return p[t,m]*(1-(u-m))+p[t,m+1]*(u-m)

def speedtest(a,rv,p,detail=False):
    ii,jj=np.triu_indices(19,1)
    # q=M_Ab/M_Aa. Remove common outer motion. The separation has no gamma term.
    v=a[:,1]-rv[:,1]
    q=np.linspace(.42,1.1,681)
    track=-(1+1/q[:,None])*v[None,:]
    field=scorepairs(p.mean(axis=0),track)
    score=field.mean(axis=1)
    i=np.argmax(score)
    group=a[:,0]//90
    jack=np.array([q[field[:,(group[ii]!=g)&(group[jj]!=g)].mean(axis=1).argmax()] for g in np.unique(group)])
    arms=np.array([q[scorepairs(m,track).mean(axis=1).argmax()] for m in p])
    if detail:
        print("all, regions, 90-day block deletions, jackknife error",q[i],arms,jack,np.std(jack)*np.sqrt(len(jack)-1))
        print("mean residual correlations best, q=.665, stationary, atmosphere, flips, no shift", np.r_[score[i],score[np.argmin(abs(q-.665))],[scorepairs(p.mean(axis=0),u).mean() for u in (-a[:,1],-a[:,8],-track[i],v*0)]])
    return q,score,arms,jack
