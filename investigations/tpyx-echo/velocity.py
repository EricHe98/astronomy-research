"""Spatial and spectral measurements. No distance is used in finding peaks."""
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from forecast import XY, REGION
from muse import C, LINES


def obs(k):
    f = np.load(C/f'spec{k}.npz')
    cube, ref, sc, v = (f[a] for a in ('cube','ref','sc','v'))
    Y, X = np.indices(cube.shape[-2:])
    X = (X-ref[0])*sc[0]
    Y = (Y-ref[1])*sc[1]
    return cube, v, X, Y


def extract(o, xy, radius=.6, line=0):
    cube, v, X, Y = o
    r = np.hypot(X-xy[0], Y-xy[1])
    sel = (r<radius) & np.isfinite(cube[line,0])
    area = np.abs((X[0,1]-X[0,0])*(Y[1,0]-Y[0,0]))
    cover = sel.sum()*area/(np.pi*radius**2)
    if cover<.70:
        return None, cover
    return np.nanmean(cube[line][:,sel],axis=1),cover


def mad(a):
    return np.median(abs(a-np.median(a)))*1.4826


def profile(v, y, line=0):
    wings = (abs(v-90)>1250)&(abs(v-90)<2750)
    x1, x2 = (np.median(v[wings&(s*v>0)]) for s in (-1,1))
    y1, y2 = (np.median(y[wings&(s*v>0)]) for s in (-1,1))
    residual = y - (y1+(v-x1)*(y2-y1)/(x2-x1))
    smooth = gaussian_filter1d(residual,1.15/1.25)
    noise = max(mad(smooth[wings]),mad(residual[wings])*.48,1.e-12)
    ii = find_peaks(smooth)[0]
    ii = ii[abs(v[ii]-90)<=1000]
    ii = ii[np.argsort(-smooth[ii])]
    if not len(ii):
        return [], smooth/noise
    peaks = []
    for i in ii:
        if len(peaks) and (smooth[i]<max(4*noise,smooth[ii[0]]/3)):
            break
        dq = .5*(smooth[i-1]-smooth[i+1])/(smooth[i-1]-2*smooth[i]+smooth[i+1])
        vel = v[i]+(v[i+1]-v[i])*dq
        if all(abs(vel-p[0])>=150 for p in peaks):
            peaks.append((vel,smooth[i]/noise))
    return peaks,smooth/noise


def measure(o,xy,radius=.6,line=0):
    y,cov=extract(o,xy,radius,line)
    if y is None:
        return [],cov
    return profile(o[1][line],y,line)[0],cov


def controls(o, k):
    # East and west groups lie on the projected minor axis. Exclude target neighborhoods.
    xy=XY*1.072
    T=np.radians(np.arange(0,360,10))
    points=np.array([(r*np.cos(t),r*np.sin(t)) for t in T for r in (3.0,3.8,4.6)
                     if abs(np.cos(t))>.76 and np.min(np.linalg.norm(xy-[r*np.cos(t),r*np.sin(t)],axis=1))>1.3])
    for sign in [-1,1]:
        hits=[]
        for p in points[sign*points[:,0]>0]:
            pk,_=measure(o,p)
            if pk and pk[0][1]>=5:
                hits.append(pk[0][0])
        print('benchmark',k,sign,'detections',len(hits),'median',np.median(hits) if hits else None,'all',np.rint(hits))
    rng=np.random.default_rng(355041+k)
    blank=[]
    # Trial positions outside the bright ring, not spatially independent.
    for t in np.linspace(0,2*np.pi,96,endpoint=False):
        y,_=extract(o,9*np.array([np.cos(t),np.sin(t)]))
        if y is not None:
            blank.append(y)
    if not blank:
        return
    v=o[1][0]
    nfalse, recovered, split, usable=0,0,0,0
    for y in blank:
        ps,_=profile(v,y)
        nfalse+=bool(ps and ps[0][1]>=5)
        # Non-Gaussian line, random width, integrate with instrument response in real sky.
        for j in range(8):
            a=rng.uniform(-550,550)
            b=a+(1 if a<0 else -1)*rng.uniform(220,450)
            amp=12*mad(y[abs(v-90)>1250])
            def point(x):
                w=rng.uniform(34,75)
                return .8*np.exp(-.5*((v-x)/w)**2)+.2*np.exp(-.5*((v-x-35)/(1.25*w))**2)
            inj=y+amp*point(a)
            p,_=profile(v,inj)
            recovered+=bool(p and p[0][1]>=5 and abs(p[0][0]-a)<60)
            q,_=profile(v,inj+.65*amp*point(b))
            split+=bool(len(q)>1 and all(any(abs(z[0]-t)<60 for z in q) for t in (a,b)))
            usable+=1
    print('sky peaks >=5',nfalse,len(blank),'single double',recovered,split,usable)

if __name__=="__main__":
    for i in range(3):
        controls(obs(i),i)
