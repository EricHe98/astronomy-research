"""Small software tests only. None of these examples counts as sky evidence."""
import unittest
from types import SimpleNamespace
from align import *
from sky import locate,E,N
from clockfit import assess,score,SID
from stability import remove


class Checks(unittest.TestCase):
    def test_windows(self):
        x=visits()
        self.assertEqual(x.groupby(["date","sca"]).size().value_counts().to_dict(),{648:18,216:18})
        p=read("visits")
        self.assertEqual(p.groupby("date").listed.sum().to_dict(),dict(early=216,late=579))
        self.assertTrue(p.header.is_unique)
        self.assertTrue(p.start.is_unique)

    def test_adverse_match(self):
        # A clean reference ensemble, two detections in one radius, a flag, an absence.
        sky=unit(80+np.arange(24)/1000,np.full(24,-69.))
        rest=sky[:-1].copy()
        field=SimpleNamespace(sky=np.vstack([rest,rest[-3]]),code=np.zeros(len(sky),int),
                              flux=np.ones(len(sky)),err=np.full(len(sky),.01))
        field.tree=cKDTree(field.sky)
        field.code[-2]=4
        x=dict(sky=sky,role=np.array(["cal"]*20+["near"]*4),inside=[True],
               shift=np.zeros((1,3)),shift_n=np.zeros(1))
        for k in ["flux","error","code","match"]:
            x[k]=np.full((1,len(sky)),np.nan)
        align(x,field,0)
        self.assertEqual(x["code"][0,-4:].tolist(),[3,0,4,2])
        self.assertEqual(np.isfinite(x["flux"]).sum(),21)

    def test_alias_and_window(self):
        rng=np.random.default_rng(741)
        t=np.arange(648)*118/86400
        f,g=8.798,11.391
        e=np.full(len(t),.01)
        y=.07*np.cos(2*np.pi*t*f)+.035*np.sin(2*np.pi*t*g)+rng.normal(0,.01,len(t))
        y[0]=1.5
        y[55:74]=np.nan
        noise=dict(comparisons=30,primary_noise=.002,second_noise=.002)
        for d,n,expect in [(0,648,True),(SID,648,False),(0,216,False)]:
            r=assess(t[:n],y[:n],e[:n],f,g+d)
            score(r,noise)
            self.assertEqual(r["screen"],expect)
            self.assertEqual(r["n"],n-19)
            self.assertGreaterEqual(r["second_err"],.004)
            if d:
                self.assertGreater(r["max_daily"],1)
        self.assertEqual(assess(t,y,e,f,np.nan)["status"],"no_frequency")

    def test_cycle(self):
        t=np.arange(648)
        a=t%108
        y=np.sin(3*a)
        ry,rx=remove(y,np.column_stack([a,t]),t,a,np.ones(len(t)))
        self.assertLess(np.max(abs(ry)),1.e-12)
        self.assertLess(np.max(abs(rx[:,0])),1.e-12)
        self.assertGreater(np.std(rx[:,1]),100)

    def test_map_orientation(self):
        close=np.exp(-((E+.1)**2+(N+.05)**2)/.014)
        far=np.exp(-((E+.1)**2+(N+.84)**2)/.014)
        xy,_,_=locate(np.array([close,close,far,-far]))
        np.testing.assert_allclose(xy,[[-.1,-.05],[-.1,-.84]],atol=.025)
        self.assertGreater(np.linalg.norm(xy[0]-xy[1]),.7)


if __name__=="__main__":
    unittest.main()
