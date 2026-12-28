"""Detector registration, sky rotation and reference subtraction for STIS."""
import numpy as np
from scipy.ndimage import map_coordinates as sample,median_filter, gaussian_filter as smooth
from obtain import ids,C,fits
import warnings
S=.05077
PA=128.
r=np.arange(-4,4.001,.025);z=np.arange(-.6,.6001,.025)
U,V=np.meshgrid(r,z)
def basis(a):
 t=np.radians(a-PA)
 return np.array([[np.sin(t),np.cos(t)],[np.cos(t),-np.sin(t)]])
def center(d,deep):
 y=213 if deep else 67;x=309 if deep else 307
 a=np.r_[35:68] if deep else np.r_[25:50];a=np.r_[-a,a]
 means=[]
 for sign in [-1,1]:
  p=d[y+sign*a+np.arange(-7,8)[:,None],x+a].astype(float)
  prof=np.median(p/np.max(p,axis=0),axis=1)
  i=np.argmax(prof[3:12])+3
  l,m,b=prof[i-1:i+2]
  means.append(i-7+0.5*(l-b)/(l+b-2*m))
 return np.array([x+(means[0]-means[1])/2,y+np.mean(means)])
def raw(i):
 with fits.open(C/(i+'_crj.fits')) as h:
  d=h[1].data.astype(float);dq=h[3].data;b=h[1].header
  a=b['ORIENTAT'];e=b['EXPTIME'];deep=i[-2]=='3'
  ctr=center(d,deep)
  n=95 if deep else 65
  Y,X=np.mgrid[-n:n+1,-95:96]
  co=[Y+ctr[1],X+ctr[0]]
  bad=(dq&16)!=0
  d[bad]=median_filter(d,3)[bad]
  valid=((dq&~16)==0)&(d<93000)&(d>0)
  image=sample(d,co,order=3)/e
  good=sample(valid.astype(float),co,order=1)>.999
  dist=np.hypot(X,Y)
  usable=good & (abs(X)>(13 if deep else 9)) & (abs(abs(Y)-abs(X))>5) & (Y<76)
  frame=basis(a)
  cross=frame[1,0]*X+frame[1,1]*Y
  sky=abs(cross)>7
  norm=np.median(image[usable&sky&(dist>38)&(dist<58)])
  return image/norm,usable,sky,a,ctr,n
def median(stack):
 with warnings.catch_warnings():
  warnings.simplefilter("ignore",RuntimeWarning)
  return np.nanmedian(stack,axis=0)
REF=['obiw33','obiw37','odlv02','odlv04','oe3m03','oebg03']
def reduce(years,step,tilt=0,ref=False,control=False):
 keys=[i for y in years for i in ids(y,step)]
 frames=[raw(i) for i in keys]
 model=median([np.where(m&sky,d,np.nan) for d,m,sky,*_ in frames[:9]])
 if ref:
  stars=[raw(v+f'0{step}0') for v in REF]
  model=median([np.where(m,d,np.nan) for d,m,*_ in stars])
 result=[]
 for i,(d,m,sky,a,ctr,n) in zip(keys,frames):
  ratio=d/model;use=m&sky&np.isfinite(ratio)
  # normalize to the other rolls outside the disk
  D=d-np.nanmedian(ratio[use])*model
  ok=m&np.isfinite(D)
  X,Y=basis(a+tilt)
  co=[n+(Y[0]*U+Y[1]*V)/S,95+(X[0]*U+X[1]*V)/S]
  pix=sample(np.where(ok,D,0),co,order=1)
  weight=sample(ok.astype(float),co,order=1)
  result.append(np.where(weight>.975,pix,np.nan))
 return np.array(result).reshape(len(years),3,len(z),len(r))
def plot(years):
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(len(years),2,figsize=(15,2.1*len(years)),squeeze=False)
 for j,step in enumerate([3,1]):
  a=reduce(years,step)
  for y,row,images in zip(years,axes,a):
   image=median(images)
   x=image*r**2
   top=np.nanpercentile(x,99.3)
   row[j].imshow(x,origin='lower',extent=[-4,4,-.6,.6],cmap='magma',vmin=-.2*top,vmax=1.1*top)
   row[j].set_title(f'{y} {step} {top:.2f}')
 plt.tight_layout()
 plt.savefig(C/'disk.png')
if __name__=='__main__':
 import sys
 plot(list(map(int,sys.argv[1:])))
