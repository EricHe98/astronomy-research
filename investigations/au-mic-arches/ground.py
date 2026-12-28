from irdis import *
from scipy.ndimage import gaussian_filter1d as blur
from scipy.signal import find_peaks
def bend(h):
 finite=np.isfinite(h)
 h=blur(np.interp(r,r[finite],h[finite]),2.)
 b=h-.5*(np.roll(h,10)+np.roll(h,-10))
 return b
def local(h):
 b=bend(h)
 l=find_peaks(b,distance=6)[0]
 l=l[(r[l]>=1.20-1e-6)&(r[l]<=2.65)&(b[l]>0)]
 return np.column_stack([r[l],1000*b[l]])
def angleset(y,stride):
 data,ang,ii=raw(y,stride)
 out=process(data,ang)
 np.savez(C/f'v{y}.npz',samples=out,ids=ii,ang=ang)
 print(y,len(ii),flush=True)
def report(y):
 t=np.load(C/f'v{y}.npz')
 samples=t['samples']
 print(y,len(samples),'angle',t['ang'].min().round(1),t['ang'].max().round(1))
 im=median(samples.mean(1))
 h=spine(im)
 print('abs',peaks(h).round(3)[:,0],'bends',local(h).round(3).tolist(),'NW',local(h[::-1]).round(3).tolist(),flush=True)
if __name__=='__main__':
 for k in sys.argv[1:]:
  y=int(k)
  angleset(y,6 if y==2021 else 1)
  report(y)
