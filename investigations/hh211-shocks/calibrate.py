"""Injection and control tests established before measuring the primary contrast."""
import numpy as np
from scipy.ndimage import gaussian_filter,shift
from register import AXIS,CROSS,DX
from motion import correlate
def field(ties):
    d=ties[:,5:7]-ties[:,:2]
    # Compact and stable sources for local differential comparison
    keep=(ties[:,[4,9]].max(axis=1)<3.6)&(np.abs(np.log(ties[:,7]/ties[:,2]))<np.log(1.7))
    for use in (np.ones(len(keep),bool),keep):
        pos=ties[use,:2]
        mu=d[use]
        i,j=np.triu_indices(len(mu),1)
        near=np.linalg.norm(pos[i]-pos[j],axis=1)<20
        ref=(mu[i]-mu[j])[near]@AXIS
        print("field",len(mu),np.median(mu,axis=0), np.std(mu@AXIS),len(ref),np.round(ref,4))
    return max(.020,np.sqrt(np.mean(ref**2)) if len(ref)>=3 else np.std(d@AXIS))
def calibration(images,band,M=24,sites=(3,4,5,6)):
    # Test equal and unequal movements against real nearby shock textures.
    rng=np.random.default_rng(7713)
    dx=DX[band]
    out=[]
    for gap in (0.,.128):
        for i in range(M):
            est=[]
            for j in range(2):
                idx=sites[(2*i+j)%len(sites)]
                a=images[idx,0].astype(float)
                real=AXIS*(.118+(.5-j)*gap)+rng.uniform(-.035,.035)*CROSS
                y,x=(np.indices(a.shape)-len(a)//2)*dx
                noise=np.std((a-gaussian_filter(a,.04/dx))[np.hypot(x,y)<1.5])
                offset=shift(a,real[::-1]/dx,order=3,mode='nearest')
                # A changing envelope, rotation-dependent blur and correlated noise
                pos=rng.uniform(-1.,1.,2)
                scale=rng.uniform(.75,1.35)*(1+.17*np.tanh((pos[0]*x+pos[1]*y)/.45))
                after=gaussian_filter(offset,rng.uniform(.01,.06)/dx)*scale
                after+=gaussian_filter(rng.normal(0,noise*1.7,size=a.shape),.75)
                after+=np.std(a)*rng.uniform(-.2,.2)*(x+y)
                m=correlate(np.stack([a,after]),dx,1.3 if idx>=7 else .75)
                est.append(m[:2]@AXIS)
            out.append([gap,i,*est,est[0]-est[1]])
    return np.array(out)
if __name__=='__main__':
    import sys
    from obtain import C
    band=sys.argv[1]
    d=np.load(C/(band+'.npz'))
    print('floor',field(d['ties']))
    z=calibration(d['images'],band)
    for t in np.split(z,2):
        print(t[0,0],t[:,-1].mean(),np.std(t[:,-1]),np.min(t[:,-1]),np.max(t[:,-1]))
