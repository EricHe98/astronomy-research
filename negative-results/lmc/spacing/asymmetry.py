"""How much can unequal eclipse wings move the apparent center?"""
from profiles import HERE, CUTS, E, P, wrap, optical, pair, save
import numpy as np
from scipy.optimize import least_squares


def split(data,event,start):
    x = wrap(data[:,1]-.5*event)
    mask = abs(x)<.13
    x,y,s = x[mask],data[mask,2],data[mask,3]
    c,d,w,h,b,_ = start
    def residual(q):
        u,depth,left,right,beta,level = q
        width = np.where(x<u,left,right)
        template = level-depth*np.exp(-.5*abs((x-u)/width)**beta)
        return (template-y)/s
    fit = least_squares(residual,[c,d,w,w,h,b],
        bounds=([-.055,.015,.012,.012,1.25,b-.2],[.055,.85,.075,.075,3.75,b+.2]),
        loss="soft_l1",f_scale=2.)
    if not fit.success:
        raise ValueError("Asymmetric fit failed")
    return dict(parameters=fit.x.tolist(),bounds=np.where(fit.active_mask!=0)[0].tolist())


def test(data):
    start = pair(data)
    fits = [split(data,j,f["params"]) for j,f in enumerate(start["fits"])]
    p,q = [z["parameters"] for z in fits]
    return dict(symmetric=start["D"],asymmetric=q[0]-p[0],fits=fits)


def smooth_variability(a):
    # Measure broad modulation away from either eclipse, then subtract
    # the fitted first and second orbital harmonics before refitting.
    t,p,f,s = a.T
    angle = 2*np.pi*p
    design = np.column_stack([np.ones(len(t)),np.cos(angle),np.sin(angle),np.cos(2*angle),np.sin(2*angle)])
    sel = (abs(p)>.115)&(abs(p)<.385)
    def resid(q):
        return ((design@q-f)/s)[sel]
    z = least_squares(resid,[1,0,0,0,0],loss="soft_l1",f_scale=2.)
    adjusted = a.copy()
    adjusted[:,2] -= design@z.x-z.x[0]
    r = pair(adjusted)
    return dict(outside=int(sel.sum()),coefficients=z.x.tolist(),D=r["D"])


def main():
    a = optical("I")
    out = []
    for j in range(4):
        data = a[np.searchsorted(CUTS,a[:,0])==j]
        z = test(data)
        z["detrended"] = smooth_variability(data)
        print(j,"symmetric, asymmetric, detrended",np.round([z["symmetric"],z["asymmetric"],z["detrended"]["D"]],5),
              "boundary", [x["bounds"] for x in z["fits"]])
        out.append(z)
    save("asymmetry.json",out)


if __name__=="__main__":
    main()
