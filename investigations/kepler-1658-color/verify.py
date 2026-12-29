"""Compare common shapes between missions. Fit no TESS occultation timings."""
from test import *
from calibrate import floor
def fit(obs,shapes,options):
 a=samples(obs,0)
 b=samples(obs,.495)
 poly,sap=options
 r=Profile(a,poly,sap)
 t=r.timing(shapes[0])
 q=Profile(b,poly,sap)
 return [r.estimate(shapes[0],t),q.estimate(shapes[1],t+shapes[2])],t
def prototype(obs):
 pri=Profile(samples(obs,0))
 sh,*shape=pri.shape()
 sec=[*shape[:2],0.]
 lag=Profile(samples(obs,.495)).timing(sec)-sh
 return shape,sec,lag
def describe(rows):
 return np.array([combine(x) for x in rows])
def report(k,early,later=None):
 shapes=prototype(k)
 print(shapes)
 print('K SC (same quarters, do not pool)',describe(fit(objects('early','S'),shapes,(1,False))[0]).round(1))
 f=floor(np.load(CACHE/'control.npz'))
 for i,opt in enumerate([(1,False),(2,False),(1,True)]):
  ref=describe(fit(k,shapes,opt)[0])
  print('K',opt,ref.round(2))
  for name,w in [('start',early),('reserve',later),('all',early+later if later else None)]:
   if w is None:continue
   rows,t=fit(w,shapes,opt)
   y=describe(rows)
   print(name,np.round(t*180,2),y.round(2))
   if i==0:
    print([(v,*(round(combine(r[r[:,1]==v])[0]) for r in rows)) for v in np.unique(rows[0][:,1])])
    q=run_null(w,*shapes[:2])
    summary(q)
    err=np.maximum(np.std(q[:,[0,6]],axis=0,ddof=1),y[:,1])
    for pred in [1.,1.09,1.22]:
     var=err**2+(ref[:,1]*pred)**2+(ref[:,0]*pred*f[0])**2
     print(pred,(y[:,0]-ref[:,0]*pred)/var**.5)
if __name__=='__main__':
 import sys
 k=objects('early','K')
 early=objects('early','T')
 report(k,early,objects('reserve','T') if '--reserve' in sys.argv else None)
