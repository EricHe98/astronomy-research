"""Differential imaging of IRDIS archive cubes at the fixed Hubble disk PA."""
import subprocess,os,io,sys
import numpy as np
from scipy.ndimage import gaussian_filter, median_filter, map_coordinates
from astropy.io import fits
from vlt_fetch import order,name,C
from stis import U,V,r,z,median,basis
from ridge import spine,peaks

def first_frame(i):
 path=name(i)
 if not path.exists(): path=path.with_suffix('.prefix')
 with path.open('rb') as f: compressed=f.read(9400000)
 cmd=(['wsl.exe','-d','Ubuntu-20.04','--exec'] if os.name=='nt' else [])+['gzip','-dc']
 p=subprocess.run(cmd,input=compressed,capture_output=True)
 data=io.BytesIO(p.stdout)
 h=fits.Header.fromfile(data)
 assert (h['NAXIS1'],h['NAXIS2'],h['BITPIX'],h['ESO INS4 DROT2 MODE'])==(2048,1024,-32,'ELEV')
 a=np.frombuffer(p.stdout,dtype='>f4',count=2048*1024,offset=data.tell()).reshape(1024,2048).astype(np.float32)
 start,end=h['ESO TEL PARANG START'],h['ESO TEL PARANG END']
 offset=(((end-start)+180)%360-180)
 angle=start+offset*.5/h['NAXIS3']+135.99-1.75
 return a,angle,h
def cache(i):
 file=C/(i.replace(':','_')+'.npz')
 if not file.exists():
  im,angle,h=first_frame(i)
  off=[h['ESO INS1 DITH POSX'],h['ESO INS1 DITH POSY']]
  parts=[];ctr=[]
  for d in np.hsplit(im,2):
   y,x=np.where(d>16000)
   ctr.append([np.median(x),np.median(y)])
   small=d[130:890,108:868]
   parts.append(gaussian_filter(median_filter(small,3),1.))
  np.savez(file,d=parts,ctr=np.array(ctr)-[108,130],off=off,angle=angle)
 with np.load(file) as f:return [f[k] for k in ('d','ctr','off','angle')]
def raw(y,stride):
 items=order(y)[::stride]
 items=[i for i in items if name(i).exists() or name(i).with_suffix('.prefix').exists()]
 images,centers,offsets,angles=map(np.array,zip(*map(cache,items)))
 ctr=np.median(centers-offsets[:,None,:],axis=0)
 print(y,len(items),ctr.flatten(),np.round(angles[[0,-1]],1),flush=True)
 # Input angles rotate sky to detector. The reference center is common up to measured dithers.
 data=[]
 for im,off in zip(images,offsets):
  pair=[]
  for d,(x,yc) in zip(im,np.rint(ctr+off).astype(int)):
   b=d[yc-348:yc+349,x-348:x+349]
   pair.append(b)
  data.append(pair)
 return np.array(data),angles,items
def process(data,angles,filt=16,exclusion=17,rotate=0):
 # Stellar halo filtering on detector, subtract a median of other orientations.
 stack=data-gaussian_filter(data,(0,0,filt,filt))
 samples=[]
 for k,angle in enumerate(angles):
  X,Y=basis(angle+rotate)
  co=np.array([348+(Y[0]*U+Y[1]*V)/(.01225*1.0062),348+(X[0]*U+X[1]*V)/.01225])
  others=np.abs((angles-angle+90)%180-90)>exclusion
  if others.sum()<1:continue
  pair=[]
  for j in range(2):
   pix=map_coordinates(stack[k,j],co,order=1)
   ref=np.median([map_coordinates(d,co,order=1) for d in stack[others,j]],axis=0)
   pair.append(pix-ref)
  samples.append(pair)
 return np.array(samples)
def summary(years,strides):
 import matplotlib.pyplot as plt
 fig,ax=plt.subplots(len(years),2,figsize=(15,len(years)*2.3),squeeze=False)
 for y,row,stride in zip(years,ax,strides):
  data,angles,ii=raw(y,stride)
  samples=process(data,angles)
  image=median(samples.mean(1))
  x=image*r**2
  row[0].imshow(x,origin='lower',cmap='magma',vmin=-25,vmax=60,extent=[-4,4,-.6,.6])
  row[0].set_title(str(y))
  for i in (0,1,2):
   d=median(samples[:,i]) if i<2 else image
   h=spine(d)
   row[1].plot(r,h,alpha=.5 if i<2 else 1)
   if i==2:print(y,peaks(h).round(3).T.tolist(),flush=True)
  row[1].set(xlim=(.6,3.7),ylim=(-.1,.19))
 plt.tight_layout();plt.savefig(C/'vlt.png')
if __name__=='__main__':
 summary([2017,2021,2023,2024],[4,12,4,4])