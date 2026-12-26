"""Estimate missing-light colors from non-simultaneous OGLE photometry at matched phases."""
import json
import numpy as np
from frames import CACHE,HERE,FIELD
from optical import save


def observations(name,band):
    c = json.loads((HERE/"catalog.json").read_text())["entries"][name]["current"]
    t,m,e = np.loadtxt(CACHE/band/(name+".dat")).T
    ok = np.isfinite(t+m+e)&(e>0)&(e<.25)
    phase = (t-c["hjd"])/c["period"]
    return t[ok],(phase[ok]+.5)%1-.5,10**(-.4*(m[ok]-19.))


def color(ratio):
    return -2.5*np.log10(np.maximum(ratio,1e-10))


def estimate(tables,width,matching,seed):
    # Fixed orbital windows. Bootstrap the nights jointly to preserve any
    # dependence of V and I measurements taken on the same night.
    rng = np.random.default_rng(seed)
    t,p,i = tables[0]
    u,q,v = tables[1]
    all_nights,idx = np.unique(np.floor(np.r_[t,u]),return_inverse=True)
    k,l = idx[:len(t)],idx[len(t):]
    base_i = (abs(p)>.17)&(abs(p)<.33)
    base_v = (abs(q)>.17)&(abs(q)<.33)
    both = (abs(q)<width)|(abs(q)>.5-width)
    q_on = q[both]
    delta = abs((q_on[:,None]-p+.5)%1-.5)
    nearest = [np.where(row<matching)[0] for row in delta]
    if min(map(len,nearest))<6:
        raise ValueError("Insufficient I sampling")
    def calc(w):
        wi,wv = w[k],w[l]
        bi = np.median(np.repeat(i[base_i],wi[base_i]))
        bv = np.median(np.repeat(v[base_v],wv[base_v]))
        vals = [np.repeat(i[sel],wi[sel]) for sel in nearest]
        if any(len(x)==0 for x in vals):
            return None
        vi = np.array([np.median(arr) for arr in vals])
        scale = wv[both]
        depths = []
        for a in [abs(q_on)<.25,abs(q_on)>.25]:
            if not np.sum(scale[a]):
                return None
            fi = np.median(np.repeat(vi[a],scale[a]))
            fv = np.median(np.repeat(v[both][a],scale[a]))
            depths.append([1-fi/bi,1-fv/bv])
        di,dv = np.array(depths).T
        if min(*di,*dv)<=0:
            return None
        c = color(bv/bi)
        s = dv/di
        param = [c,*di,*dv,*(c+color(s)),*color(s),1-max(s)]
        if max(di.sum(),dv.sum())>=1 or max(s)>=1:
            residual = np.nan
        else:
            residual = c+color((1-dv.sum())/(1-di.sum()))
        return [*param,residual]
    n = len(all_nights)
    point = calc(np.ones(n,int))
    samples = [z for _ in range(1200) if (z:=calc(np.bincount(rng.integers(0,n,n),minlength=n))) is not None]
    names = ["out_color","primary_I","secondary_I","primary_V","secondary_V",
             "primary_lost","secondary_lost","primary_excess","secondary_excess",
             "min_extra_V_conditional","residual_color_conditional"]
    def pack(z,dist):
        values = dist[np.isfinite(dist)]
        return dict(point=z if np.isfinite(z) else None,n_valid=len(values),
                    interval=np.percentile(values,[2.5,50,97.5]).tolist() if len(values)>50 else None)
    result = {name:pack(z,dist) for name,z,dist in zip(names,point,np.array(samples).T,strict=True)}
    return dict(halfwidth=width,match=matching,nI=int(len(t)),nV=int(len(u)),primary_V_count=int(sum(abs(q_on)<.25)),
                secondary_V_count=int(sum(abs(q_on)>.25)),matched_I_min=min(map(len,nearest)),statistics=result)


def main():
    path = CACHE/"ecl.dat"
    colors = [round(float(s[27:33])-float(s[20:26]),3) for s in path.read_text().splitlines()
              if "-" not in s[20:33]]
    results = dict(both_bands=len(colors),at_least_as_blue=sum(c<=-.590 for c in colors),systems={})
    for name in FIELD:
        tables = [observations(name,b) for b in "IV"]
        result = {}
        for j,(width,matching) in enumerate([(.025,.006),(.02,.004),(.035,.009)]):
            res = estimate(tables,width,matching,97000+j)
            result[str(width)] = res
            d = res["statistics"]
            print(name[-5:],width,[round(z["point"],3) if z["point"] is not None else None for z in d.values()],flush=True)
        results["systems"][name] = result
    save("colors.json",results)


if __name__=="__main__":
    main()
