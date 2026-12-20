"""Software tests against literal weighted expansion and full least squares."""
import numpy as np
from tess_fit import solve,frequencies
from tess_rules import repeated_median
from periods import SID,factor


def main():
    rng=np.random.default_rng(735)
    t=np.sort(np.r_[rng.uniform(0,11,300),rng.uniform(15,25,390),27.5])+1630
    obs=rng.normal(size=(len(t),5))
    quoted=rng.uniform(.4,1.6,len(t))
    freqs=[4.31,4.31-SID,4.31/2]
    a,emp,form,ap,k=solve(t,obs,freqs,quoted)
    # Construct a separate design including all block intercepts and slopes.
    t0=t-t.min()
    blocks=np.floor(t0/2)
    fixed=np.column_stack([b for j in np.unique(blocks) for b in
                           (1.*(blocks==j),t0*(blocks==j))])
    assert k==np.linalg.matrix_rank(fixed)
    fitted=fixed @ np.linalg.lstsq(fixed,obs,rcond=None)[0]
    np.testing.assert_allclose(ap,(obs-fitted)[:,0],atol=1e-11)
    for j,f in enumerate(freqs):
        d=np.column_stack((np.cos(2*np.pi*t0*f),np.sin(2*np.pi*t0*f),fixed))
        p=np.linalg.pinv(d)
        coeff=p @ obs
        np.testing.assert_allclose(a[j],coeff[:2],atol=1e-10)
        resid=(obs-d @ coeff)[:,0]
        e=np.linalg.norm(resid)/np.sqrt(len(t)-k-2)*np.linalg.norm(p[:2],2)
        np.testing.assert_allclose(emp[j],e,rtol=1e-10)
        np.testing.assert_allclose(form[j],np.linalg.norm(p[:2]*quoted,2),rtol=1e-10)
    for n in range(2,25):
        values=rng.integers(0,15,size=n)
        index=rng.integers(0,n//2,size=n)
        _,index=np.unique(index,return_inverse=True)
        m=max(index)+1
        w=rng.multinomial(m,np.full(m,1/m),size=100)[:,index]
        expected=[np.median(np.repeat(values,v)) for v in w]
        np.testing.assert_equal(repeated_median(values,w),expected)
    x=frequencies(4.31,4.31-SID)
    for freq in x:
        assert np.all(freq>=.5) and len(freq)<=40
        for f in freqs:
            assert np.all(abs(freq-f)>=.08-1e-10)
    np.testing.assert_equal(factor([.495,1.01,2.02,1.011,np.nan],np.ones(5)),[.5,1,2,0,np.nan])
    print("PASS exact block regression, propagated noise, group medians, sidebands and harmonics")


if __name__=="__main__":
    main()
