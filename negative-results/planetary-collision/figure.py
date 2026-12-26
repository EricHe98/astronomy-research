import pandas as pd, numpy as np, json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,3,figsize=(13,4.2))
# A: HD optical + IR
g=pd.read_csv('negative-results/planetary-collision/hd166191-gaia.csv').dropna(subset=['g_mag'])
ax[0].plot(2010+g.g_obs_time/365.25,g.g_mag-g.g_mag.median(),'.',ms=4,label='Gaia G - median')
v=pd.read_csv('negative-results/planetary-collision/hd166191-neowise.csv')
ax[0].plot(1858.5+v.mjd/365.25,v.w2-np.median(v.w2[:6]),'o-',color='darkred',ms=4,label='NEOWISE W2 - early')
ax[0].invert_yaxis(); ax[0].set(xlabel='year',ylabel='mag (brighter up)',title='A  HD 166191 at the top\n(known collision)'); ax[0].legend(fontsize=7)
# B: pool brightening
d=pd.read_csv('negative-results/planetary-collision/leads.csv')
d=d[d.scored]
ax[1].scatter(d.bright2_2nd,d.bright1,s=8,alpha=.5,label='960 dips with a 2-year baseline')
l=d[d.source_id==2995576720721521280]; ax[1].scatter(l.bright2_2nd,l.bright1,s=90,marker='s',color='darkorange',label='2995… dusty lead')
h=d[d.source_id==4066318531598567424]; ax[1].scatter(h.bright2_2nd,h.bright1,s=90,marker='*',color='darkred',label='HD 166191')
ax[1].axhline(0,color='gray',ls='--')
ax[1].set(xlabel='second-brightest W2 visit vs baseline (mag)',ylabel='W1 brightening (mag)',title='B  Dust brightens both bands\nartifacts move W2 alone',xlim=(-.1,.5),ylim=(-.2,.45)); ax[1].legend(fontsize=7)
# C SPHEREx
for k,c,lab in [('HD166191','darkred','HD 166191'),('ASASSN-21qj','darkorange','ASASSN-21qj'),('2995576720721521280','steelblue','2995… dusty lead')]:
 s=pd.read_csv(f'negative-results/planetary-collision/spherex-{k}.csv')
 s['bin']=pd.cut(s.wl,[.7,1.2,1.8,2.5,3.5,5.1]); gg=s.groupby('bin',observed=True).agg(wl=('wl','median'),f=('flux','median'))
 ax[2].plot(gg.wl,gg.f/gg.f.iloc[0],'o-',color=c,label=lab)
w=np.linspace(.8,5,50); bb=lambda w,T=6000: w**-3/(np.exp(14387.77/(w*T))-1)
ax[2].plot(w,bb(w)/bb(np.array([.97]))[0],'k--',label='6,000 K photosphere')
ax[2].set(xlabel='wavelength (µm)',ylabel='flux / flux near 1 µm',title='C  SPHEREx 2025–26\nHD and the lead still have dust',yscale='log'); ax[2].legend(fontsize=7)
fig.tight_layout(); fig.savefig('negative-results/planetary-collision/figure.png',dpi=200)
print('ok')
