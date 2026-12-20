"""Explore time-dependent eclipse intervals in OGLE I. No Roman inputs."""
from profiles import *
from scipy.signal import find_peaks

YEAR = 365.25
REF = 2458000.


def arrays(data,method="free"):
    parts = np.searchsorted(CUTS,data[:,0])
    t,p,f,s = data.T
    event = (abs(p)>.25).astype(int)
    x = wrap(p-.5*event)
    pars = np.zeros((len(data),6))
    for part in range(4):
        z = pair(data[parts==part],method)
        for j in (0,1):
            pars[(parts==part)&(event==j)] = z["fits"][j]["params"]
    ok = abs(x)<.13
    return np.column_stack([t,x,f,s,event-.5,pars[:,1:]])[ok]


def design(t,k,model,period=None,quadratic=False,offset=False):
    y = (t-REF)/YEAR
    cols = [np.ones(len(t)),y]
    if quadratic:
        cols.append(y**2)
    if offset or model!="wave":
        cols.append(k)
    if model in ("linear","parabola"):
        cols.append(k*y)
    if model=="parabola":
        cols.append(k*y**2)
    if model=="wave":
        a = (2*np.pi/period)*y
        cols.extend([k*np.cos(a),k*np.sin(a)])
    return np.column_stack(cols)


def solve(data,model,period=None,quadratic=False,offset=False):
    t,x,f,s,k,d,w,h,b,tilt = data.T
    mat = design(t,k,model,period,quadratic,offset)
    def resid(q):
        return (b+tilt*x-d*np.exp(-.5*abs((x-mat@q)/w)**h)-f)/s
    def jac(q):
        u = (x-mat@q)/w
        y = -.5*d*h*np.sign(u)*abs(u)**(h-1)*np.exp(-.5*abs(u)**h)/w/s
        return mat*y[:,None]
    result = least_squares(resid,np.zeros(mat.shape[1]),jac=jac,loss="soft_l1",f_scale=2.,
                           ftol=1.e-8)
    if not result.success:
        raise ValueError("Timing fit did not converge")
    q = result.x
    epoch = np.full(2,2461374.)
    expected = design(epoch,np.array([-.5,.5]),model,period,quadratic,offset)@q
    answer = dict(years=period,cost=result.cost,coef=q.tolist(),extrapolated_D=expected[1]-expected[0])
    if model=="wave":
        answer["amplitude"] = np.linalg.norm(q[-2:])
    return answer


def scan(data,**kwargs):
    # Uniform frequency grid. Refine each local trough separately.
    from scipy.optimize import minimize_scalar
    freqs = np.linspace(1/100.,1/2.,300)
    def fun(x):
        return solve(data,"wave",1/x,**kwargs)["cost"]
    grid = np.array([fun(v) for v in freqs])
    minima = []
    for i in find_peaks(-grid)[0]:
        result = minimize_scalar(fun,bounds=(freqs[i-1],freqs[i+1]),method="bounded")
        minima.append(solve(data,"wave",1/result.x,**kwargs))
    for i in (0,-1):
        minima.append(solve(data,"wave",1/freqs[i],**kwargs))
    return sorted(minima,key=lambda z:z["cost"])[:5]


def main():
    a = optical("I")
    data = arrays(a)
    out = dict(simple={})
    for model in ("constant","linear","parabola"):
        for quad in (False,True):
            value = solve(data,model,quadratic=quad)
            print(model,quad,round(value["cost"],2),round(value["extrapolated_D"],5),flush=True)
            out["simple"][model+("_quadratic_clock" if quad else "")] = value
    for key,arr,kw in [("nominal",data,{}),("free_offset",data,dict(offset=True)),
                       ("quadratic_clock",data,dict(quadratic=True)),("local_slope",arrays(a,"slope"),{})]:
        z = scan(arr,**kw)
        out[key] = z
        print(key,[(round(r["years"],3),round(r["cost"],2),round(r["amplitude"],5),
                    round(r["extrapolated_D"],5)) for r in z[:3]],flush=True)
    season = np.floor((data[:,0]-2455300)/YEAR).astype(int)
    out["omit_season"] = {}
    for yr in np.unique(season):
        group = data[season!=yr]
        result = scan(group)[0]
        out["omit_season"][str(yr)] = result
        print(yr,round(result["years"],3),round(result["extrapolated_D"],5),flush=True)
    save("clock.json",out)


if __name__=="__main__":
    main()
