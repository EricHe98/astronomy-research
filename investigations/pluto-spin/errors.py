from spin import *
IDS=[11556,12725,12801,12897,13315,13667]
def stats(i,m,col=4):
 z=np.load(C/f'stats{i}.npy')
 inj=np.load(C/f'recover{i}.npy')
 j=25+12*m
 p=inj[(inj[:,1]==m)&(inj[:,5]<2.25)&(inj[:,6]==0)]
 ok=valid(z,j)
 p=p[ok[p[:,0].astype(int)]]
 mean=[]
 for t,y,ang,err,n,g in bins(z,j,col):
  sel=(z[:,16]==g)&ok
  sample=p[z[p[:,0].astype(int),16]==g]
  q=np.array([np.median(sample[sample[:,2]==theta,3 if col!=5 else 4]) for theta in np.unique(sample[:,2]) if (sample[:,2]==theta).sum()>=2])
  if len(q)<4:continue
  a,b,c=np.percentile(q,[16,50,84])
  merr=1.086*(c-a)/(2*b)
  ap=np.load(C/f'ap{i}.npy')[sel,m,1]
  ratio=1.04*np.median(ap/z[sel,j+4])
  diff=-2.5*np.log10(max(ratio,.01))
  mean.append([t,y,ang,err,merr,max(merr,err),n,g,*np.mean(z[sel,4:10],axis=0),i,diff])
 return np.array(mean)
if __name__=='__main__':
 for i in IDS:
  if not (C/f'recover{i}.npy').exists():continue
  for m in [0,1]:
   d=stats(i,m)
   t,y,a,err,merr,sig=d.T[:6]
   res=y-.11*np.log(a+.06)
   print(i,m,len(t),np.round([np.median(err),np.median(merr),np.median(sig),np.mean(res),np.std(res),np.ptp(res)],3))
   if i==13667:
    for ang in (a,np.log(a+.06)):
     listing(t,y,ang,sig,[1.829,.4295][m])
