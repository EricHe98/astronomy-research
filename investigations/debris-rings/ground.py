import numpy as np
from search import base,waves,BANDS,Search,frequencies
P=np.array([10.02045216,11.36979825,7.644432])
EP=np.array([4294.82734316,4295.16877910,4295.06097633])

def template(d):
    t,y,n=d.T
    w=np.sqrt(n)
    x=np.column_stack([waves(t,24/P[1],6),base(t),waves(t,24/P[0]),waves(t,24/P[2])])
    c=np.linalg.lstsq(x*w[:,None],y*w,rcond=None)[0][:12]
    return c/np.hypot(c[0],c[6]),t[0]

def pred(t,fit,period=P[1]):
    c,start=fit
    return waves(np.r_[start,t],24/period,6)[1:]@c

def decode(rows,stars,loose=False):
    t,nid,band,flags,see=rows.T[:5]
    good=(flags==0)&(see<=4)
    m,e,f,r=stars.transpose(2,0,1)
    ok=(e<=.10)&(r<2)&(f==0)
    if loose:
        good=t>0
        ok=(r<2)&(e<.3)&(f>=0)
    delta=np.zeros_like(m)
    for b in [1,2,3]:
        i=band==b
        ref=np.nanmedian(np.where(ok[i]&good[i,None],m[i],np.nan),0)
        delta[i]=m[i]-ref
    # Exclude target from all baselines and omit each control from its own.
    diff=np.zeros_like(delta)
    for j in range(m.shape[1]):
        pick=np.arange(m.shape[1])>0
        pick[j]=False
        zp=np.nanmedian(np.where(ok[:,pick],delta[:,pick],np.nan),axis=1)
        diff[:,j]=delta[:,j]-zp
    flux=np.where(good[:,None]&ok,100*(10**(-.4*diff)-1),np.nan)
    return flux

def between(t,sec):
    lo,hi=(4290,4318.45) if sec==108 else (4318.45,4346)
    return (t>=lo)&(t<hi)

def center(x,groups):
    y=x.copy()
    for j in np.unique(groups):
        k=groups==j
        y[k]-=np.mean(x[k],axis=0)
    return y

def regression(x,y,b):
    x=center(x,b)
    z=center(y,b)
    coef=x.T@z/(x*x).sum(0)
    return coef,(x.T@z)*coef

def jack(x,y,b,night):
    amp,gain=regression(x,y,b)
    a=np.unique(night)
    jk=np.array([regression(x[night!=v],y[night!=v],b[night!=v])[0] for v in a])
    return amp,jk.std()*np.sqrt(len(a)-1),gain,jk.min(),jk.max()

def test(rows,y,fit,sec,scramble=True):
    t,n,b=rows.T[:3]
    use=between(t,sec)&np.isfinite(y)
    t,n,b,y=(a[use] for a in [t,n,b,y])
    x=pred(t,fit)
    vals=jack(x,y,b,n)
    ans=[len(t),len(np.unique(n)),*vals]
    if scramble:
        _,idx=np.unique(n,return_inverse=True)
        rng=np.random.default_rng(60908+sec)
        sh=rng.uniform(0,P[1]/24,(max(idx)+1,8192))
        rx=pred((t[:,None]+sh[idx]).ravel(),fit).reshape(len(t),-1)
        sim,g=regression(rx,y,b)
        ans+=[np.sum((sim>0)&(g>=vals[2]))]
    return np.array(ans)
