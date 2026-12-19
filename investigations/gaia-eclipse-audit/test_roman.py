"""Numerical tests for ambiguity, calibration, phase coverage and clustering."""
from types import SimpleNamespace
from catalogues import read,np
from roman import measure,finish,gaps,setup
from joint import interval


def exercise(v,variable=False):
    n=648 if v=="late" else 216
    cols=2+30+20
    a=SimpleNamespace(name="test",type="example",basis="G_width",scale=.2,
                      frequency=2.,frequency_error=0.)
    f=np.full((n,cols),100.)
    if variable:
        f[np.arange(n)%324<60,0]=65.
    # Whole-frame zero point drift must affect comparison and target alike.
    f*=np.linspace(.8,1.2,n)[:,None]
    z=dict(flux=f,err=f*.01,reference=np.full(cols,100.),reference_code=np.zeros(cols),
           code=np.zeros_like(f,dtype="u1"),ties=np.full(n,20),listed=np.ones(n,bool),
           refkey="example",role=np.repeat(["near","control","cal"],[2,30,20]),
           bjd=np.arange(n)/648,row=np.arange(cols),ra=np.zeros(cols),dec=np.zeros(cols),
           sep=np.r_[.01,.46,3+np.arange(cols-2)*.1])
    z["reference"][1]=110.
    both=finish(measure(a,v,z)[0])
    assert both.row.tolist()==[0,1] and not both.unambiguous.any()
    z["reference"][1]=25.
    clean=finish(measure(a,v,z)[0]).iloc[0]
    assert clean.measurable and not clean.isolated
    if v=="late":
        assert clean.quiet== (not variable)
        assert abs(clean.upper-.01-(-2.5*np.log10(.65) if variable else 0.))<1e-10
    else:
        assert clean.contradiction==variable and not clean.quiet
    z["code"][:,2:14]=2
    z["flux"][:,2:14]=np.nan
    failed=finish(measure(a,v,z)[0]).iloc[0]
    assert failed.controls==18 and not failed.measurable


def main():
    assert len(setup())==289
    for v in ("early","late"):
        for state in (False,True):
            exercise(v,state)
    np.testing.assert_allclose(gaps(np.array([0,.1,.15,.8]),1.,0.),[.65]*3)
    # Repeating the same detector cannot make the interval narrower.
    a=np.arange(1,19)
    k=(a<7)
    np.testing.assert_allclose(interval(a,k),interval(np.repeat(a,20),np.repeat(k,20)))
    print("PASS: position ambiguity, brightness controls, missing rows, phase wrap and detector resampling")


if __name__=="__main__":
    main()
