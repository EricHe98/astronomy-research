"""Offline replay from measured photometry, saved optimizer endpoints and predictions."""
from datetime import datetime,timedelta
import numpy as np
from dynamics import trajectory
from ground import GKEYS,NIGHTS,night,forecast,sign_test,transit,nanshan
from model import K,one
from reference import clock,free_shape
from test_duration import spec,scores

LABELS=['main','stretch','quadratic','small','large','wide','formal','fine',*[f'omitQ{i}' for i in range(1,18)],'fast','red','blue','early','late','free']
FULL=[*range(28),30]
PARTIAL=[('9b_1_arc',),('9b_6_arc',),('9b_7_iac','9b_8_tjo'),('9c_1_olt',),('9c_2_arc',),('9c_4_not',)]
def data():
    with np.load("kepler.npz") as a,np.load("external.npz") as e,np.load("orbits.npz") as o:
        obs=clock(a["events"],a["points"])
        raw={k:e[k] for k in e.files if k.startswith('9')}
        return obs,raw,o['variants'],o['sky']

def widths(s,v):
    distance=s[...,2]
    rad=(1+np.take(K,s[...,0].astype(int)))*v[...,1,None]
    return 48*np.sqrt(np.maximum(rad**2-distance**2,0))/s[...,3]

def jack(y):
    return np.sqrt((len(y)-1)*np.var(y,axis=0))

def trend(x,y):
    return np.polyfit((x-x.mean())/365.25,y*60,1)[0]

def slopes(a):
    for j in (0,1):
        u=a[a[:,0]==j]
        qs=np.unique(u[:,2])
        t,d=np.array([u[u[:,2]==q,3:5].mean(0) for q in qs]).T
        yield [trend(t,d),jack([trend(t[qs!=q],d[qs!=q]) for q in qs])]

def index(a):
    return (a[:,1]-1+375*a[:,0]).astype(int)

def cost(a,s,d,tf=1.,df=4.):
    rows=index(a)
    x=(s[:,rows,1]-a[:,3])*1440/np.hypot(a[:,5]*60,tf)
    y=(d[:,rows]-a[:,4])*60/np.hypot(a[:,6]*60,df)
    return np.stack([(x*x).sum(axis=1),(y*y).sum(axis=1)],axis=1)

def check_orbits(obs,v,s):
    d=widths(s,v)
    assert s.shape==(31,2,562,4)
    assert (v[:,:,7]>90).all() and (v[:,0,13]<90).all() and (v[:,1,13]>90).all()
    with np.load('orbits.npz') as a:
        q=a["search"]
        assert np.array_equal(q[:,0],np.arange(1,41))
        print("same side starts",q[(q[:,8]-90)*(q[:,14]-90)>0,0])
        print("cost range by branch")
        for mask in ((q[:,8]-90)*(q[:,14]-90)<0,(q[:,8]-90)*(q[:,14]-90)>0):
            print(np.percentile(q[mask,3:5].sum(1),[0,100]))
        print("fixed b masses and total costs", a['mass'][:7,1],a["mass"][:,4:6].sum(1).reshape(2,-1).round(2))
    with np.load("kepler.npz") as k:
        r,p,sc=k['events'],k['points'],k['short']
    assert [len(r),len(obs),len(np.unique(sc[:,0]))]==[103,95,59]
    imp,free=free_shape(r,p)
    print("fitted impacts",imp,"events",len(r),"used",len(obs))
    alternatives={1:clock(r,p,"stretch"),2:clock(r,p,order=2),25:clock(r,p,short=sc),26:clock(r,p,limb=(.25,.20)),27:clock(r,p,limb=(.45,.34)),28:obs[obs[:,2]<=10],29:obs[obs[:,2]>=7],30:free}
    checks=[]
    for i,label in enumerate(LABELS):
        select=alternatives.get(i,obs)
        if 8<=i<25:select=obs[obs[:,2]!=i-7]
        floors={5:(2.,8.),6:(0.,0.)}.get(i,(1.,4.))
        c=cost(select,s[i],d[i],*floors)
        checks.append(abs(c-v[i,:,2:4]).max())
    print("maximum cost change with finer integration",max(checks))
    assert max(checks)<.10
    np.testing.assert_allclose(v[0,:,2:4],[[81.06,57.44],[79.83,34.78]],atol=.01)
    print("cost (time, width)",v[0,:,2:4])
    print("net gains",dict(zip(LABELS,(v[:,0,2:4]-v[:,1,2:4]).sum(1).round(3).tolist())))
    print("quarter slopes and delete-one scatter (min/yr)")
    for i in [0,1,2,25,26,27,30]:
        print(LABELS[i],np.round(list(slopes(alternatives.get(i,obs))),3).ravel())
    hold=np.array([cost(obs[obs[:,2]==q],s[q+7],d[q+7]) for q in range(1,18)])
    win=hold[:,0]-hold[:,1]
    print("unseen quarters gains, count positive",win.sum(0), (win>0).sum(0),win.sum(1).round(2))
    for b in (0,1):
        ib,ic,node=np.deg2rad(v[0,b,[7,13,14]])
        tilt=np.rad2deg(np.arccos(np.cos(ib)*np.cos(ic)+np.sin(ib)*np.sin(ic)*np.cos(node)))
        print("branch, tilt, masses",b,tilt,v[0,b,[4,10]])
        for j,alt in enumerate(trajectory(v[0,b,4:],span=6940)):
            alt[:,0]+=4969.305
            a=s[0,b]
            delta=abs(a[a[:,0]==j][:len(alt),1:]-alt).max(0)
            print("adaptive check (s, AU, AU/day)",delta*[86400,1,1])
            assert np.all(delta < [.4/86400,1.e-8,1.e-8])
            obsj=obs[obs[:,0]==j]
            row=index(obsj)
            t=a[row,1]
            moving=d[0,b,row];speed=a[row,3]
            fixed=moving.mean()*speed.mean()/speed
            print("predicted slopes, fixed chord slope",trend(t,moving),trend(t,fixed))
    for epoch in range(168,176):
        n=374+epoch
        t=s[FULL,:,n,1]
        u=d[FULL,:,n]
        with np.load("orbits.npz") as grid:
            sample=grid["draws"][:,:,epoch-168]
        print("local fit 16 and 84%",np.round(np.percentile(sample,[16,84],axis=1),5).ravel())
        print(epoch,datetime(2000,1,1,12)+timedelta(days=t[0,1]-1545))
        for cat in (t,u):
            print(np.round(np.stack([cat[0],cat.min(0),cat.max(0),jack(cat[8:25])]),5).ravel())
    assert d[FULL,1,545].max()<d[FULL,0,545].min()

def ground_checks(raw,v,s,w):
    def pair(i):
        return [forecast(q,raw,row[1]) for row,q in zip(v[i],s[i])]
    preds=pair(0)
    assert set(raw)=={k for group in [*NIGHTS,*PARTIAL] for k in group}
    main=night(raw,preds)
    np.testing.assert_allclose(main[:,:2], [[10.66,7.93],[15.39,12.26],[11.23,11.52]],atol=.02)
    print("KOINet fixed, profiled, shifts min",main)
    print("partials",night(raw,preds,groups=PARTIAL).round(3))
    for key in GKEYS:
        print(key, np.round([row[key] for row in preds],6).ravel(),night(raw,preds,groups=[[key]]).round(2).ravel())
    for opt in [dict(order=1),dict(order=2),dict(limb=(.25,.20)),dict(limb=(.45,.34))]:
        print(opt,night(raw,preds,**opt)[:,:2].round(2).ravel())
    for i in (1,2,3,4,5,6,7,25,26,27,28,29,30):
        q=pair(i)
        if i in (28,29):
            print(LABELS[i],"fixed",night(raw,q)[:,0],"same-side errors vs nominal (min)",[round((q[1][k][0]-preds[1][k][0])*1440,2) for k in GKEYS[-3:]])
            for row in q:
                for k in row: row[k][0]=preds[1][k][0]
        print(LABELS[i],"free timing",night(raw,q)[:,1].round(2))
    cross=stress(raw,v,s)
    print("range over paired refits by night",np.stack([cross.min(0),cross.max(0)]))
    print("joint range",np.percentile(cross.sum(1),[0,100],axis=0))
    print("delete-one minima",np.min(cross.sum(1)[:,None]-cross,axis=(0,1)))
    assert .4<cross[:,:,1].sum(1).min()<.8 and cross[:,1:].min()>4
    print("separate site shifts, July gain",night(raw,preds,groups=[[k] for k in GKEYS[:4]])[:,1].sum())
    for minutes in (15,30,60,120):
        x=sign_test(raw,preds,minutes)
        print("conditional blocks",minutes,(x.sum(0)>0).sum(1),(x>0).all(axis=0).sum(1))
    z=nanshan(w,s[0],v[0,:,1])
    t,y=w[w[:,0]==1,1:].T
    print("Wang 2016",z,"free Nanshan",one(t,(y-1)*1000,np.median(np.diff(t)),0,(.37,.28)))
    assert len(w)==785 and 33<z[1,1]<35


def stress(raw,v,s):
    """A full cross of the refit and test passband variations, and site-specific timings."""
    trial=[]
    for i in [0,1,2,3,4,5,6,7,25,26,27,30]:
        preds=[forecast(q,raw,row[1]) for row,q in zip(v[i],s[i])]
        for opt in [(.25,.20),(.35,.28),(.45,.34)]:
            trial.append(night(raw,preds,limb=opt)[:,:2])
    return np.array(trial)

def tess_rivals(t,v,s):
    from model import TESS,profile,signal
    out=[]
    for e in sorted(set(t[t[:,3]>0,0].astype(int))):
        j,_,_,center=spec(e)
        a=t[(t[:,0]==e)&(t[:,2]==0)&(t[:,3]>0)]
        x,y=a[:,6:].T
        dt,w=a[0,4:6]
        B=np.linalg.qr(np.vander(x,2))[0]
        y=(y-B@(B.T@y))/w
        result=[]
        for row,q in zip(v[0],s[0]):
            t0,d,impact=transit(q[375*j+e-1],j,row[1])
            h=x[:,None]+24*(center-t0)-np.arange(-45,46,1)[None,:]/60
            a=signal(h,dt,profile(j,d,TESS,impact))
            a-=B@(B.T@a)
            g=np.maximum(0,-y@a)**2/(a*a).sum(0)
            result.append([g[45],g.max()])
        out.append([j,e,*(np.subtract(result[1],result[0]))])
    return np.array(out)

def tess_checks(t):
    with np.load("calibration.npz") as a:
        for j in (0,1):
            ee=[int(e) for e in a if e.isdigit() and spec(int(e))[0]==j]
            S=np.array([a[str(e)] for e in ee])
            G=S[:,:,:,1]-S[:,:,:,0]
            z=G.sum(0)
            idx=np.array([e in [287,288,289,143] for e in ee])
            hits=((z>np.sort(z[1])[-4])&(G[idx].sum(0)>0)&(G[~idx].sum(0)>0)).sum(1)
            print("calibration empty/constant/forecast",hits)
            assert hits[2]==[4,3][j]
            for alt in (0,1):
                line=[]
                for e in ee:
                    b=t[(t[:,0]==e)&(t[:,2]==alt)&(t[:,3]>0)]
                    if not len(b):continue
                    dt,w=b[0,4:6]
                    g=scores(*b[:,6:].T,dt,e,[0,1])[0]/w**2
                    line.append(g[1]-g[0])
                print(ee,alt,np.round(line,3),sum(line),int(sum(z[1]>=sum(line))))
                if not alt:assert abs(sum(line)-[-1.19,3.24][j])<.02

if __name__=='__main__':
    obs,raw,v,s=data()
    check_orbits(obs,v,s)
    with np.load("external.npz") as ext:
        ground_checks(raw,v,s,ext['wang'])
        tess_checks(ext['tess'])
        comp=tess_rivals(ext['tess'],v,s)
        for j in (0,1):
            print("TESS retrospective fixed and free",j,comp[comp[:,0]==j,2:].sum(0))
    print("Kepler, orbit predictions, ground comparisons and TESS sensitivity reproduced.")
