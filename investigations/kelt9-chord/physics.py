"""Forward tests. The injected silhouette is independent of the edge fit."""
from functools import lru_cache
import numpy as np
from scipy.ndimage import uniform_filter1d
from edges import ELEMENTS, measure,events

P=ELEMENTS['K'][1]
REFERENCE=1710.
EPOCHS=np.array([1697.,1723.,2434.,2811.,3354.,3560.])
RATE=.0144

def width(b,scale=3.15):
    return P*1440/np.pi*np.arcsin(np.sqrt((1-b*b)/(scale**2-b*b)))

def disk(n):
    j=np.arange(n)+.5
    phi=j*np.pi*(3.-np.sqrt(5.))
    return np.sqrt(j/n)*np.array([np.cos(phi),np.sin(phi)])

@lru_cache(maxsize=64)
def light(b,angle=-85.,tilt=41.,flat=.089,dark=.16,scale=3.15,k=.081,
          limb=(.1588,.2544),ns=1024):
    """Occult a projected oblate spheroid. Unit = R_equator. Visible z is positive."""
    i,lam=np.deg2rad([tilt,angle])
    sx,sy,sz=np.sin(i)*np.sin(lam),np.sin(i)*np.cos(lam),np.cos(i)
    excess=(1.-flat)**-2-1
    qzz=1.+excess*sz**2
    def bright(x,y):
        dot=sx*x+sy*y
        p=excess*dot*sz
        discr=p*p-qzz*(x*x+y*y+excess*dot**2-1)
        z=(np.sqrt(np.maximum(discr,0))-p)/qzz
        height=dot+sz*z
        j=excess*height
        mu=(z+sz*j)/(np.sqrt((x+sx*j)**2+(y+sy*j)**2+(z+sz*j)**2)+1.e-16)
        low=1-mu
        cos2=height**2/np.maximum(1.e-16,x*x+y*y+z*z)
        return np.where(discr>0,(1-limb[0]*low-limb[1]*low**2)*(1-dark*(1-cos2)),0.)
    base=bright(*disk(30000)).mean()
    dx,dy=disk(ns)*k
    t=np.arange(-1580,1581)*.1
    v=np.zeros(len(t))
    for ii in np.array_split(np.arange(len(t)),40):
        a=t[ii,None]*2*np.pi/(1440*P)
        v[ii]=bright(scale*np.sin(a)+dx,-b*np.cos(a)+dy).mean(1)
    # Convolve at 0.1 min intervals with the 120 s cadence.
    avg=uniform_filter1d(v,20,mode="constant")
    return t-.05,-1.e6*k*k*avg/base

def simulated(b,angle=-85.,**kw):
    t,v=light(b,angle,**kw)
    s=np.arange(-155,156,2.)
    return measure('K',s,np.interp(s,t,v))

def trajectory(dt,b0=.2,rate=RATE,spin=-.31,**kw):
    return simulated(b0+dt*rate,-85.+dt*spin,**kw)

def variants():
    return {"nominal":{},"spherical":{"flat":0.,"dark":0.},"weak":{"flat":.04,"dark":.08},
    "steep":{"dark":.26,"limb":(.30,.25)},"mirror":{"tilt":139.},"scale":{"scale":3.10},
    "no_node":{"rate":0.},"low_b":{"b0":.155},"finer":{"ns":3072}}

def forecasts():
    dt=(EPOCHS-REFERENCE)/365.25
    print("spherical",width(.2+dt*RATE)-width(.2))
    print("opposite",width(.2-dt*RATE)-width(.2))
    norms=np.array([trajectory(t) for t in dt])
    print("injected widths, midpoints, depths",norms[:,[0,1,4,8]].round(3))
    for name,kw in variants().items():
        u=trajectory(0.,**kw);v=trajectory(dt[-2:].mean(),**kw)
        print(name,"width",round(u[0],3),"change",np.round((v-u)[[0,1,2,6]],3))
    h=dt[-2:].mean()
    for rate in [RATE-.0025,RATE+.0025,-RATE]:
        print("rate",rate,(trajectory(h,rate=rate)[0]-trajectory(0.)[0]).round(3))
    return norms

def inject(data,offsets=(.25,.75),rates=(0.,RATE)):
    trials={}
    for key,stream in data.items():
        a,s=key
        if a!="K":continue
        dt=(EPOCHS[[14,15,41,55,75,82].index(s)]-REFERENCE)/365.25
        for rate in rates:
            tm,v=light(.2+rate*dt,-85.-(dt*.31 if rate else 0.))
            for off in offsets:
                for i,mid,t,y,p in events(key,stream,off):
                    model=np.interp(t,tm,v,left=0,right=0)
                    m=measure(a,t,y+model)
                    if m is not None:
                        trials[rate,off,s,i]=[mid,m[0],measure(a,t,p+model)[0]]
    return trials
if __name__=="__main__":forecasts()
