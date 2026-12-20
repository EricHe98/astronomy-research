"""Numerical checks of season splitting and neighbours. No astronomical inference."""
import numpy as np
from ground_phase import ANCHOR,predict,choice,score_series


def test():
    x=np.array([.998,.02,.1,.01,.015,.3,.8,.81,.6,.2])
    z=np.array([0.,.999,.355,.985])
    y=np.arange(len(x),dtype=float)
    delta=abs(x[:,None]-z)
    ix=np.argsort(np.minimum(delta,1-delta),axis=0,kind="stable")
    np.testing.assert_allclose(predict(x,y,z),np.median(y[ix[:5]],axis=0))
    np.testing.assert_allclose(predict(np.zeros(8),y[:8],np.zeros(3)),2.)
    rng=np.random.default_rng(901)
    t=ANCHOR+365.25*np.repeat(np.arange(5),80)+rng.uniform(1.,340.,400)
    y=np.cos((t-ANCHOR)*2*np.pi/1.263)
    e=np.full(len(t),.01)
    a,b=score_series(t,y,e,.326,1.263)
    assert a["winner"]=="ogle" and a["winner_always"] and a["gain"]>.4 and len(b)==5
    v,w=score_series(t,y,e,1.263,.326)
    np.testing.assert_allclose([v["gain"],v["direct_gain"]],[-a["gain"],-a["direct_gain"]])
    assert v["winner"]=="gaia"
    e[:200]=np.nan
    v,w=score_series(t,y*0,e,.326,.326)
    assert v["valid"]==200 and len(w)==3 and v["winner"]=="unresolved"
    assert score_series(t[:90],y[:90],e[:90],.326,.326)[0]["reason"]=="sparse years"
    assert choice([.1,.2,.3,.4,.5,.7,.5])["winner"]=="unresolved"


if __name__=="__main__":
    test()
    print("PASS circular phases, year masks, ties, swapped clocks and missing values")
