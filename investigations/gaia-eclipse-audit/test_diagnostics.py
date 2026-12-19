"""Check orientation, permutation, and two-way resampling arithmetic without a cache."""
from types import SimpleNamespace
from scipy.stats import spearmanr
from itertools import product
from catalogues import pd,np
from axis_test import projected,differences,corr,med_boot,shuffle
from directions import axis,change
from astrometry import angles
from paired_stress import medians


def main():
    w=SimpleNamespace(ra=np.array([359.9999,.0001,359.9999]),dec=np.array([0.,0.,.001]))
    np.testing.assert_allclose([axis(w,0,1),axis(w,0,2),change(178.,2.)],[90,0,4])
    psi=angles("(0, 179, 181, 179, 181, 179, 181, 179, 181, NaN)")
    assert abs(psi-180.)<1e-8
    p=np.arange(0,360,5.)
    mag=18.-.12*np.exp(-.5*(.5*projected(33.,p)/.1)**2)
    assert differences(mag,projected(33.,p))>.02
    theta=np.array([1,90,170,341,0,23])
    y=np.random.default_rng(1018).normal(size=len(p))
    v=projected(theta,p)
    score=corr(v,y)
    assert np.allclose(score,[spearmanr(k,y).statistic for k in v])
    d=np.array([1,1,2,4,6,6])
    r0=med_boot(d,score,1000)
    draw=np.random.default_rng(1018).integers(1,19,size=(1000,18))
    values=[np.concatenate([score[d==k] for k in row]) for row in draw]
    ref=np.quantile([np.median(x) for x in values if len(x)],[.025,.975])
    assert np.allclose(ref,r0)
    # Compare the batched within-detector permutations to exhaustive assignments.
    z=pd.DataFrame(dict(late_det=d,source_id=list(range(6)),theta=theta,r=score))
    obs={k:(p,np.roll(y,7*k)) for k in range(6)}
    z["r"]=[corr(v[k],obs[k][1]) for k in range(6)]
    outcomes=[]
    for j,k in product([0,1],repeat=2):
        ids=[j,1-j,2,3,4+k,5-k]
        vals=[corr(v[a],obs[i][1]) for i,a in enumerate(ids)]
        outcomes.append(np.median(vals)>=z.r.median()-1e-12)
    fixed,_,_,prob=shuffle(z,obs)
    assert fixed==2 and abs(prob-np.mean(outcomes))<.025
    times=np.array([[1.,3.,2.],[np.nan,1.,np.nan],[2.,3.,np.nan],[.1,.2,.3]])
    weight=np.array([[1,1,0],[1,3,1],[0,0,2],[1,1,3]])
    np.testing.assert_allclose(medians(times,weight),[2.,1.,np.nan,.3],equal_nan=True)
    print("PASS: bearings, wrapping, ranks, cluster weights and exact permutation reference")


if __name__=="__main__":
    main()
