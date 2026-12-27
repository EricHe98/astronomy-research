"""Sky and clock projections. Time is JD - 2400000. Lengths are AU or mas."""

import numpy as np

EPOCH = 57936.875
RAD = np.pi / 180.0
TAU = np.pi * 2
AU = 1731.45684



def elements(p, e, w, tp, i=90, node=0, K=1, plx=1):
    return np.array([p, e, RAD * w, TAU * (EPOCH - tp) / p, RAD * i, RAD * node, K, plx])


def orbit(t, z):
    p, e, w, m = np.moveaxis(np.asarray(z)[..., :4], -1, 0)[..., None]
    M = m + TAU * (t - EPOCH) / p
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(10):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = np.cos(E) - e
    y = np.sqrt(1 - e**2) * np.sin(E)
    return x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)


def select(a, bright=False, allccd=False):
    x = np.array(a).copy()
    if allccd:
        x[:, 3:5] = x[:, 6:8]
    else:
        x = x[x[:, 5] >= 3]
    x[:, 4] = np.hypot(x[:, 4], 0.25 if bright else 0.045)
    return x


def plate(x):
    t, th, par = x[:, :3].T
    n, e = np.cos(th * RAD), np.sin(th * RAD)
    yr = (t - EPOCH) / 365.25
    return np.c_[n, e, yr * n, yr * e, par]


def fit(x, extra=None, sub=0.0):
    A = plate(x)
    if extra is not None:
        A = np.column_stack((A, extra))
    B = A / x[:, 4, None]
    y = (x[:, 3] - sub) / x[:, 4]
    v = np.linalg.lstsq(B, y, rcond=None)[0]
    r = y - B @ v
    return r @ r, v, r


def scan(x):
    A = plate(x) / x[:, 4, None]
    q = np.linalg.qr(A)[0]
    y = x[:, 3] / x[:, 4]
    r = y - q @ (q.T @ y)
    f = np.linspace(1 / 2500, 1 / 100, 3601)
    ph = TAU * f[:, None] * (x[:, 0] - EPOCH)
    H = np.stack([np.sin(ph), np.cos(ph)], axis=-1) / x[:, 4, None]
    B = np.concatenate([H * A[None, :, j, None] * x[None, :, 4, None] for j in [0, 1]], axis=-1)
    B -= q @ (q.T @ B)
    L = B.swapaxes(1, 2)
    h = L @ r
    gain = np.sum(h * np.linalg.solve(L @ B, h[..., None])[..., 0], axis=1)
    j = np.argmax(gain)
    return 1 / f[j], gain[j], r @ r


def ti(x, z):
    U, V = orbit(x[:, 0], z)
    n, e = plate(x)[:, :2].T
    return np.stack([U * n, U * e, V * n, V * e], axis=-1)


def orient(x, z):
    chisq, b, r = fit(x, ti(x, z))
    M = b[5:].reshape(2, 2)
    a = np.linalg.svd(M, compute_uv=False)[0]
    inc = np.arccos(np.clip(np.linalg.det(M) / a**2, -1.0, 1.0)) / RAD
    return np.array([chisq, b[4], a, inc])



# Period in days, eccentricity, spectroscopic omega in degrees, JD-2400000
SPEC = {'V1334': (1932.8,.233,229.8,53316.75),
'SU': (549.077,.339,223.16,43765.94),
'V350':(1466.15,.351,285.02,50556.17),
'FN':(1.2917*365.25,.218,42.07,56407.87)}
TILTS={'V1334':124.94,'SU':81.28,'V350':48.34}

def read(a,k,allccd=False,floor=None):
 x=select(a,k in ('SU','V1334'),allccd)
 if floor is not None:x[:,4]=np.hypot(x[:,4],floor)
 return x

def phase(x,k):return ti(x,elements(*SPEC[k]))

def linear(x,W,nuis=None):
 X=plate(x)
 if nuis is not None:X=np.column_stack([X,nuis])
 A=X/x[:,4,None]
 b=np.linalg.pinv(A)
 r=np.c_[x[:,3],W]/x[:,4,None]
 rp=r-A@(b@r)
 return rp[:,0],rp[:,1:],b@r

def fit_orbit(x,W,nuis=None):
 # At fixed node the first coefficient is the semimajor axis, the
 # second is a cos(i). Search both poles, including the face-on edges.
 from scipy.optimize import minimize_scalar
 r,B,pars=linear(x,W,nuis)
 C=B.T@B
 D=B.T@r
 def opt(angs):
  u=np.cos(angs)
  v=np.sin(angs)
  z=np.zeros_like(u)
  A=np.stack([np.stack([u,v,z,z],axis=-1),np.stack([z,z,-v,u],axis=-1)],axis=-2)
  L=A@C@A.swapaxes(-1,-2)
  d=A@D
  t=np.linalg.solve(L,d[...,None])[...,0]
  valid=abs(t[...,1])<=abs(t[...,0])
  gain=(d*t).sum(axis=-1)
  for s in [-1,1]:
   g=np.array([1,s])
   scale=(d@g)/(g@L@g)
   alt=scale*(d@g)
   use=~valid | (alt>gain)
   gain=np.where(use,alt,gain)
   t=np.where(use[...,None],scale[...,None]*g,t)
   valid=np.ones_like(valid)
  return gain,t,A
 grid=np.linspace(0,np.pi,91)[:-1]
 n=grid[np.argmax(opt(grid)[0])]
 res=minimize_scalar(lambda a:-opt(a)[0],bounds=(n-.04,n+.04),method='bounded',options={'xatol':1e-10})
 assert res.success
 n=res.x
 gain,(a,c),A=opt(n)
 b=np.array([a,c])@A
 p=pars[:,0]-pars[:,1:]@b
 e=r-B@b
 chi=e@e
 inc=np.arccos(np.clip(c/a,-1,1))/RAD
 return np.array([chi,p[4],abs(a),inc,(n/RAD+180*(a<0))%360,gain]),e

def basic(a,k):
 x=read(a,k)
 print(k,len(a),len(x),np.percentile(x[:,4],[10,50,90]),'span',np.ptp(x[:,0]))
 for xp in [x,read(a,k,True)]:
  W=phase(xp,k)
  print('scan',np.round(scan(xp),4),'free',orient(xp,elements(*SPEC[k])).round(4))
  res,e=fit_orbit(xp,W)
  print('orbit',res.round(4),'resids',np.percentile(abs(e),[50,90,100]).round(2))
