"""Fixed-period challenge, recovery in real cadences and full-search nulls."""
import numpy as np
from search import Search, groups, weights, plate, partial, design, orient, size, alpha, CUT
from search import outer

P=.60*365.25
FLOOR=.1

def random_tracks(a,period,mass,e,n,rng):
    """Random inclinations isotropic and mean anomalies uniform in time."""
    ci=rng.uniform(-1.,1.,n)
    node,w=rng.uniform(-np.pi,np.pi,(2,n))
    ph=rng.random(n)
    beta=orient(node,ci,w)*alpha(period,mass)
    return np.einsum("sni,si->ns",design(a,period,e,ph),beta)

def fixed(a,y,period=P,floor=FLOOR,nuisance=None,draws=2048):
    x=plate(a)
    if nuisance is not None:x=np.c_[x,nuisance]
    e=weights(a,floor)
    z=design(a,period)
    m=np.c_[x,z]/e[:,None]
    inverse=np.linalg.pinv(m)
    v=y/e
    b=inverse@v
    res=v-m@b
    null=partial(v,np.linalg.qr(x/e[:,None])[0])
    # Whole-block wild residuals. Inflate for leverage of these same groups.
    radii=[]
    rng=np.random.default_rng(510123)
    for dt in [1.,35.]:
        g=np.cumsum(np.r_[False,np.diff(a[:,0])>dt])
        contributions=[]
        for i in np.unique(g):
            sel=g==i
            block=np.eye(sel.sum())-m[sel]@inverse[:,sel]
            ev,r=np.linalg.eigh(block)
            w=r@((r.T@res[sel])/np.sqrt(np.maximum(ev,1.e-8)))
            contributions.append(inverse[-4:,sel]@w)
        eps=rng.choice([-1.,1.],(draws,len(contributions)))@np.array(contributions)
        radii.append(np.quantile(size(eps),.99))
    # Don't report better precision than implied by visit errors under independence.
    gaussian=rng.standard_normal((draws,len(a)))@inverse[-4:].T
    radii.append(np.quantile(size(gaussian),.99))
    return dict(amp=float(size(b[-4:])),coef=b[-4:],radii=np.array(radii),cap=float(size(b[-4:])+max(radii)),gain=null@null-res@res,cost=res@res,rank=np.linalg.matrix_rank(m))

def benchmark():
    d=np.load("stars.npz",allow_pickle=False)
    for i in range(2):
        a=d['a'+str(i)]
        search=Search(a,FLOOR)
        sol=search.refine(a[:,7])
        print('benchmark',i,'n=',len(a),[(v['orbit'].round(3).tolist(),round(float(v['amp']),3),round(float(v['gain']),1)) for v in sol[:2]])
        assert abs(sol[0]['orbit'][0]/[2089.,571.3][i]-1)<.15

def simulation(s,y,injected,period=P):
    gains,chi=s.scores(np.c_[y,y[:,None]+injected])
    best=gains.argmax(0)
    peak=gains[best,np.arange(len(best))]
    # Treat the best eccentric candidate as seven parameters beyond the plate.
    z=peak/np.maximum(1.,(chi-peak)/(len(s.a)-s.q.shape[1]-7))
    right=abs(s.grid[best,0]/period-1)<.15
    return z,right,s.grid[best,0]

def comparison(verbose=False):
    d=np.load('stars.npz',allow_pickle=False)
    out=[]
    for i in range(2,50):
        a=d['a'+str(i)]
        if len(a)<30 or np.ptp(a[:,0])<1200:
            print('insufficient baseline',d['roster'][i],len(a));continue
        e=weights(a,FLOOR)
        y=a[:,7]
        s=Search(a,FLOOR)
        r=partial(y/e,s.q)*e
        scatter=np.median(np.abs(r))*1.4826
        challenge=fixed(a,y)
        rng=np.random.default_rng(20261228+i)
        inj=random_tracks(a,P,20,.10,32,rng)
        z,right,periods=simulation(s,y,inj)
        x=np.c_[plate(a),design(a,P)]/e[:,None]
        values=size((np.linalg.pinv(x)[-4:]@((y[:,None]+inj)/e[:,None])).T)
        rec=np.sum(right[1:]&(z[1:]>=40))
        if verbose:print(i-2,len(a),np.round([scatter,z[0],periods[0],challenge["amp"],challenge["cap"],rec],3))
        out.append([i-2,len(a),np.median(a[:,8]),scatter,z[0],periods[0],challenge["amp"],challenge["cap"],rec,np.sum(values+max(challenge['radii'])<alpha(P,20))])
    out=np.array(out)
    for sel in [out,out[out[:,3]<.33]]:
        print('controls, typical, raw triggers, recovered, trials, missed coverage',len(sel),np.median(sel,0).round(3),sum(sel[:,4]>=40),sel[:,8].sum(),32*len(sel),sel[:,9].sum())
    return out

def simulate_geometry():
    # Position-blind sensitivity, 0.14 mas visit errors plus 0.1 mas group jitter.
    a=np.load('design.npz')['a']
    a=np.c_[a,np.zeros(len(a)),np.full(len(a),.14)]
    g=groups(a)
    s=Search(a,FLOOR)
    rng=np.random.default_rng(5161)
    n=256
    y=rng.normal(0,.14,(len(a),n))+rng.normal(0,.1,(g.max()+1,n))[g]+outer(a)[0][:,None]
    out=[]
    for m,e in [(0,0),(10,.10),(20,.1),(20,.35),(20,.65),(40,.10)]:
        z,right,periods=simulation(s,np.zeros(len(a)),y+random_tracks(a,P,m,e,n,rng))
        print('geometry',m,e,'recover',sum((z[1:]>=40)&right[1:]),'above',sum(z[1:]>=40),'p50 and p99',np.percentile(z[1:],[50,99]).round(2))
        out.append([sum((z[1:]>=40)&right[1:]),sum(z[1:]>=40)])
    return np.array(out)
