"""Inject expanding empirical nebulae against fixed stellar light and unrelated field noise."""
import numpy as np
import pandas as pd
from scipy import ndimage as nd
from track import R,H,cut,pick
from flow import T1,T2,table,fit,quality,ratecontrast,loc,vec,weights,examine
from obtain import C

def get(l):return np.load(C/f'grid{l}.npy')
def published():
 # Banovetz et al. (2021), arXiv 2101.05288 p4 Fig 3 right. pdftoppm
 # -scale-to 4380 -x 1800 -y 345 -W 1220 -H 1110. Ten tie stars,
 # then 39 visually separable arrow bases. Multiple arrows overlap.
 anchors=np.array([[117,-72,766,635],[111,243,756,108],[-26,-46,523,594],[48,-169,647,798],[190,-243,891,919],[-274,-206,109,858],[-223,59,196,420],[353,-118,1164,711],[-322,243,29,108],[-147,-264,322,961]])
 T=np.linalg.lstsq(np.c_[anchors[:,:2],np.ones(len(anchors))],anchors[:,2:],rcond=None)[0]
 pt=np.array([[358,139],[206,221],[241,234],[208,260],[852,152],[890,140],[910,94],[922,186],[937,162],[947,149],[1056,191],[1119,205],[1095,539],[1028,615],[1056,701],[1063,717],[1058,748],[1122,758],[1115,781],[950,984],[824,986],[779,1049],[703,1006],[681,953],[499,993],[406,951],[356,903],[305,919],[293,919],[324,861],[228,835],[145,782],[118,726],[193,711],[222,731],[189,590],[171,562],[125,561],[154,532]])
 pts=np.rint((pt-T[2])@np.linalg.inv(T[:2])).astype(int)
 
 return pts
def fake(a,c,b,p):
 # Select control patches away from the remnant without conditioning on shift.
 k=np.random.default_rng(1771)
 sky=k.integers(-550,551,size=(4000,2))
 sky=sky[np.linalg.norm(sky,axis=1)>468]
 z=cut(b,sky)
 ok=(np.max(z,axis=(1,2))<.18)&(np.min(z,axis=(1,2))>-.12)
 assert ok.sum()>30
 noise=z[ok]-np.median(z[ok],axis=(1,2))[:,None,None]
 first=cut(a,p).astype(float)
 fixed=nd.gaussian_filter(cut(c,p)+.001,(0,.8,.8))*2.8
 line=nd.gaussian_filter(first,(0,.67,.67))-fixed
 rows=[]
 for rate in [0,.33,.575]:
  for rep in range(4):
   dxy=rate*p*T2/1000
   # Vary brightness, mix a gradient and perturb the sampling and PSF.
   mag=k.uniform(.55,1.40,(len(p),1,1))
   y,x=np.mgrid[-H:H+1,-H:H+1]
   gradient=1+np.einsum("ij,jkl->ikl",k.normal(0,.012,size=(len(p),2)),[x,y])
   obs=np.array([nd.shift(f,d[::-1],order=3) for f,d in zip(line,dxy,strict=True)])*gradient*mag+fixed
   obs+=noise[k.integers(len(noise),size=len(p))]
   sim=table(p,first,obs,T2)
   good=quality(sim,.88)
   error=np.linalg.norm(vec(sim)-rate*loc(sim),axis=1)*T2
   rows.append([rate,rep,int(good.sum()),fit(sim[good])[0],ratecontrast(sim[good]),(error[good]>25).sum(),np.median(error[good])])
 return pd.DataFrame(rows,columns=['input','draw','pass','rate','contrast','over25','median_mas'])
def test_stars(tag,img):
 w=np.load(C/f'reg{tag}.npy')
 u=w[w[:,7]==0]
 # Registration holdouts. Include outliers in the reported tail.
 d=np.linalg.norm(u[:,5:7],axis=1)*50
 print(tag,'holdouts',len(d),np.percentile(d,[50,90]),(d>25).sum())
 pts=np.rint(u[:,1:3]).astype(int)
 g=table(pts,cut(get('03'),pts),cut(img,pts),T1 if tag=='13' else T1+T2)
 sel=quality(g,.88)
 print('star translations',sel.sum(),g.rad[sel].median(),(np.abs(g.rad[sel])>2.5).sum(),fit(g[sel]))
 return g
if __name__=='__main__':
 a=get("03");b=get("13");c=get("cont")
 p=pick(a,c)
 print(fake(a,c,b,p))
 test_stars('13',b)
 z=published();w=table(z,cut(a,z),cut(b,z),T1)
 star=np.max(cut(c,z,6),axis=(1,2))
 print("publication region",w.speed.median(),w.speed[star<.03].median(),w.speed[star<.03].max(),sum(star<.03))
 examine(w[star<.03],"publication")
