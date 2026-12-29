"""Comparison to Waisberg Fig. 2, blind line recovery and background tests."""
from jet import *
import itertools
TRUTH=dict(zip([57894,57901,57924,57934,57949],
               [[.016,.062],[.027,.041],[-.049,.111],[-.072,.131],[-.108,.183]]))

def assess(a):
    both=0
    bias=[]
    for t,truth in TRUTH.items():
        _,r=survey(a,t)
        ha=np.array([i[0] for i in r['Ha']])
        ok=all(i[-1] for i in r['Ha']) and np.max(abs(ha-truth))<.006
        both+=ok
        ir=np.array([r['Pb'][0][0],r['Pa'][1][0]])
        print(t,ha.round(5),ok,ir.round(5))
        if ok and np.max(abs(ir-truth))<.006:
            bias.extend((ir-ha)*C_KMS/(1+ha))
    assert both>=3
    print('benchmark pairs',both,'aligned sides',len(bias),'IR minus optical',np.round(bias))

def fake(t,x,ok,z,lab,rng):
    # Inject before filtering, without correcting for displaced contaminant lines.
    v=C_KMS*np.log(x/(lab*(1+z)))
    width=rng.uniform(380,1100)
    amp=rng.choice([.12,.25,.55])
    kind=rng.integers(3)
    if kind==0:
        y=amp/(1+(v/(1.1*width))**2)
    elif kind==1:
        y=amp*np.exp(-.5*(v/np.where(v<0,width,.55*width))**2)
        if rng.random()<.5:y=amp*np.exp(-.5*(v/np.where(v>0,width,.55*width))**2)
    else:
        y=amp*(np.exp(-.5*(v/(.75*width))**2)+rng.uniform(.4,.95)*np.exp(-.5*((v-rng.choice([-1,1])*rng.uniform(1200,2500))/(.7*width))**2))
    core=abs(v)<700
    return y,amp,kind,core.any() and ok[core].mean()>=.55

def inject(a,rep=60):
    rng=np.random.default_rng(433)
    for line,j in [('Ha',0),('Ha',1),('Pb',0),('Pa',1)]:
        linew=LINES[line]
        records=[]
        for t in TRUTH:
            arm=arm_of(line,forecast(t)[j])
            x,y,good,base,err=data(a,t,arm)
            sham=x,filters(y,good)
            for i in range(rep):
                z=forecast(t)[j]+rng.uniform(-.018,.018)
                for _ in range(500):
                    lab=linew*rng.uniform(.885,1.115)
                    if (x[0]<lab*(1+z-.03) and x[-1]>lab*(1+z+.03) and
                        min(abs(lab*(1+z)/linew-1-np.array(TRUTH[t])))>.012):break
                else:raise ValueError
                model,amp,kind,valid=fake(t,x,good,z,lab,rng)
                fit=search((x,filters(y+model,good)),lab,forecast(t)[j],minimum=.10 if line=='Ha' else .075)
                off=search(sham,lab,forecast(t)[j],minimum=.10 if line=='Ha' else .075)
                def dv(r):return abs(r[0]-z)*C_KMS/(1+z) if r[-1] else np.inf
                records.append((amp,kind,valid,dv(fit),dv(off),fit[5],off[5]))
        amp,kind,ok,m,n,u,v=np.array(records).T
        q=ok==1
        print(line,j,'of',len(m),'usable',q.sum(),'within 1200',sum(q&(m<1200)),'per line shape',[sum(q&(m<1200)&(kind==k)) for k in range(3)],'wrong wavelength',sum(q&(n<1200)),'of',q.sum(),'median/84',np.percentile(m[q&(m<1200)],[50,84]).round())
if __name__=='__main__':
    a=np.load(C/'bench.npz')
    assess(a)
    inject(a)
