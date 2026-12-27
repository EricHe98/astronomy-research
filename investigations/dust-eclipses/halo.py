"""Check the astrometry, the extra width and the single-neighbour alternative."""
import numpy as np
from scipy.optimize import least_squares
from crossings import combine,system,visits
from screen import masks,solve,groupfit,sign_test

RCB='1224565824009709312'

def design(x):
    H,sky,y=system(x,acc=False)
    a=np.radians(x[:,1])
    H=np.c_[H,x[:,17],x[:,16]==0,np.sin(2*a),np.cos(2*a)]
    return H,sky,y

def photofit(x,model='one',use=None,extra=None):
    # Compare the total first moment of off-centre light in the two seasons.
    H,sky,y=design(x)
    dm=masks(x)[0]
    if extra is not None:H=np.c_[H,extra]
    s=x[:,4]
    uv=sky*np.expm1(dm[:,None]*.4*np.log(10))
    first=x[:,0]<57400
    if model=='two':uv=np.c_[uv*first[:,None],uv*~first[:,None]]
    if model=='zero':uv=np.empty((len(x),0))
    if use is None:use=np.ones(len(x),bool)
    A=np.c_[H,uv]
    beta=np.linalg.lstsq(A[use]/s[use,None],y[use]/s[use],rcond=None)[0]
    model=A@beta
    residual=(y-model)/s
    return beta[H.shape[1]:],residual[use]@residual[use],y-H@beta[:H.shape[1]],uv@beta[H.shape[1]:],residual

def jack(a):
    return np.std(a,axis=0)*np.sqrt(len(a)-1)

def sky_test(u,refmag,coef,floor=2.,gates=True):
    # Post hoc, smooth absolute loss after seeing gross SM errors. No clipping.
    base,ax,y=system(u,acc=False)
    ang=np.radians(u[:,1])
    B=np.c_[base,u[:,17],np.sin(2*ang),np.cos(2*ang)]
    if gates:B=np.c_[B,u[:,11]>10]
    err=np.hypot(floor,u[:,4])
    sky=ax*np.expm1(.4*np.log(10)*(u[:,11,None]-refmag))
    t=sky@coef
    def ls(k,off=0):
        bb=k/err[:,None]
        d=(y-off)/err
        ini=np.linalg.lstsq(bb,d,rcond=None)[0]
        fit=least_squares(lambda w:bb@w-d,ini,jac=lambda w:bb.copy(),loss='soft_l1',ftol=1e-10)
        assert fit.success
        return fit.x,fit.cost*2
    _,zero=ls(B)
    _,fixed=ls(B,t)
    h,g=ls(np.c_[B,t])
    j,e=ls(np.c_[B,sky])
    return np.r_[h[-1],zero-fixed,zero-g,j[-2:]*1e3,zero-e,e]

def astrometry(db,details=False):
    z=db[RCB]
    x=combine(z,floor=.5)
    dm,ref,deep,days,hold=masks(x)
    v=visits(x[:,0])
    coef,score,al,pred,res=photofit(x)
    dual,c2,al2,model2,res2=photofit(x,'two')
    year=x[:,0]<57400
    err=np.array([photofit(x,'two',v!=i)[0] for i in np.unique(v)])
    jk=jack(err)
    # Agnostic about which year is better. Test each against the other.
    print("AF constant / two moments (microarcsec), chi2",coef*1000,dual*1000,score,c2)
    print("Visit jackknife, difference",jk*1e3,jack(err[:,:2]-err[:,2:])*1000)
    if details:
        print("One day deleted, range",1e3*err.min(0),1e3*err.max(0))
        for mode in ['ordinary','extended','nominal','raw','plain']:
            for accepted,floor in [(False,.5),(False,.8),(True,.5)]:
                y=combine(z,accepted=accepted,floor=floor)
                f=solve(y,'blend',mode)
                print(mode,accepted,floor,len(y),*[round(float(f[k]),5) for k in ['axis','pa','gain','flips','test_gain','semester']])
        for test in [x[:,17]==0,x[:,17]==1,np.isfinite(x[:,12]),ref|deep,deep,year|~deep,~year|~deep]:
            b,c,_,_,rr=photofit(x,use=test)
            print("restricted plate",test.sum(),b*1000,c,rr[~test]@rr[~test])
        t=(x[:,0]-57936.875)/1000
        H,S,y=design(x)
        gate=x[:,16,None]==np.unique(x[:,16])
        regime=x[:,11,None]>np.array([7,8,10,12,13])
        for alt in [np.c_[gate,gate*x[:,17,None]],np.c_[regime,regime*x[:,17,None]],
                    np.c_[S*t[:,None]**2,H[:,5]*t,H[:,5]*x[:,17]],
                    np.c_[deep*x[:,5],deep*x[:,17],deep*t,deep*x[:,4]]]:
            print('extra nuisance, zero/one/two',photofit(x,'zero',extra=alt)[1],
                  *[photofit(x,k,extra=alt)[:2] for k in ['one','two']])
        for kind in ['one','two']:
            scores=[]
            for i in days:
                a=v==i
                rr=photofit(x,kind,use=~a)[4][a]
                scores.append(rr@rr)
            print('held day chi2',kind,np.round(scores,1),sum(scores))
    sm=combine(db['sm'],floor=0)
    assert np.allclose(sm[:,0],x[:,0],rtol=0,atol=1.e-5)
    base=np.percentile(x[:,11],10)
    smcheck=sky_test(sm,base,coef)
    deletion=np.array([sky_test(sm[v!=i],base,coef) for i in np.unique(v)])
    print('SM robust results',smcheck,'day errors',jack(deletion))
    u=combine(db['sm'],floor=.5)
    b,_,c,_,r,Z,_=groupfit(u,np.expm1(dm*.4*np.log(10)))
    p=Z@coef
    print("SM least squares fixed gain, ratio, vector, free chi2",(2*r-p)@p,r@p/(p@p),b,c)
    if details:
        for scale in [1,2,5]:
            for cut in [False,True]:print('SM sensitivity',scale,cut,sky_test(sm,base,coef,scale,cut))
        for mask in [deep|ref,~deep,deep,year|~deep,~year|~deep]:print('SM subset',sum(mask),sky_test(sm[mask],base,coef))
    return x,coef,al2,model2,dual,smcheck,jk

def medians(a,lab):
    return np.array([np.median(a[lab==j],axis=0) for j in np.unique(lab)])

def hubble(db):
    h=db['hst']
    # Detector counts for the short PC exposures through radius 10 px.
    a=h[(h[:,2]==10)&(h[:,3]==1)&(h[:,1]==1)]
    fl=a[:,8]*a[:,5]/a[:,4]
    b=db['band']
    allowable=np.min(fl*b[:,1:],axis=1)
    ceiling=-2.5*np.log10(allowable.max())
    print('HST maximum stellar light G proxy',ceiling,b[allowable.argmax(),0])
    out=[]
    for j,ref in [(1,[2,6,8,9]),(3,[4,5,7])]:
        alternatives=[]
        for R in [5,7,10]:
            for clean in [1,0]:
                f=h[(h[:,2]==R)&(h[:,3]==clean)]
                v=f[f[:,0]==j,9:12][0]
                ctrl=f[np.isin(f[:,0],ref),9:12]
                alternatives.extend(v/ctrl)
                if R==7 and clean:
                    ratio=v/np.median(ctrl,0)
        lo=np.min(alternatives,axis=0)
        hi=np.max(alternatives,axis=0)
        print("PC short exposure",j,ratio,lo,hi)
        out.append([ratio,lo,hi])
    return np.array(out),ceiling

def widths(db,x,coef,details=False):
    # Compare to control-star medians at matched dates, window class and FoV.
    # A single reference observed many times does not gain extra weight.
    w=db['images']
    ix=w[:,0].astype(int)
    a=x[ix]
    c=db['ref']
    sel=[]
    null=[]
    for k,row in enumerate(a):
        match=(np.abs(c[:,1]-row[0])<=1)&(c[:,2]==w[k,1])&(c[:,3]==row[17])
        block=c[match]
        controls=medians(block[:,-3:],block[:,0])
        assert len(controls)>=3
        sel.append(np.median(controls,0))
        for j in np.unique(block[:,0]):
            rest=block[block[:,0]!=j]
            null.append([j,row[0],np.median(block[block[:,0]==j,-2])/np.median(medians(rest[:,-2],rest[:,0]))])
    null=np.unique(np.array(null),axis=0)
    vis=w[:,-3:]/np.array(sel)
    days=visits(a[:,0])
    by_day=medians(vis,days)
    central=np.median(by_day,0)
    # Equivalent Gaussian FWHM. Neither a deconvolved image nor a shell radius.
    def fwhm(v):
        return 2.35482*np.sqrt(-2*np.log(np.minimum(v,1)))*18*58.93/(2*np.pi*np.arange(2,5))
    print('MTF by day',by_day[:,1])
    print('MTF median, equivalent widths, min/max',central,fwhm(central),fwhm(by_day).min(0),fwhm(by_day).max(0))
    ids=medians(c[:,-2],c[:,0])
    print('controls',len(c),ids.min(),ids.max(),np.percentile(null[:,2],[0,5,50,95,100]),len(null))
    # Use a floor no smaller than 2%, and the actual inter-visit spread if larger.
    noise=max(.02,float(np.std(null[:,2],ddof=1)),float(np.std(by_day[:,1],ddof=1)))
    jk=jack([np.median(np.delete(by_day,i,axis=0),0) for i in range(len(by_day))])
    print('MTF day scatter, jackknife',noise,jk)
    pc,cap=hubble(db)
    # Fixed point + fading point. The photocentre fixes rho * fraction
    # at the bright reference. Evaluate the exact pair visibility, not
    # the small-separation expansion. One comparison per visit group.
    norm=np.linalg.norm(coef)
    project=np.c_[np.cos(np.radians(a[:,1])),np.sin(np.radians(a[:,1]))]@coef/norm
    base=np.percentile(x[:,11],10)
    rel=10**(.4*(a[:,11]-base))
    rho0=norm*10**(.4*(cap-base))
    grid=np.arange(np.ceil(rel.max()*norm),300.01,.25)
    def pair(rho):
        frac=norm*rel/rho
        return np.sqrt(1-4*frac*(1-frac)*np.sin(np.pi*rho*project/(6*w[:,4]))**2)
    def cost(theory):
        v=vis[:,1,None] if np.ndim(theory)==2 else vis[:,1]
        return np.sum((medians(v-theory,days)/noise)**2,axis=0)
    chi=cost(pair(grid[:,None]).T)
    best=grid[chi.argmin()]
    print('trial range, best pair, score',grid.min(),grid.max(),best,chi.min(),'single',cost(1.),'common width',cost(central[1]))
    print('HST minimum separation, nominal and 0.5 mag brighter',rho0,rho0*10**(-.2))
    if details:
        print("HST cap scores",chi[grid>=rho0].min(),chi[grid>=rho0*10**(-.2)].min())
        print('perp',vis[abs(project)<.03,1],pair(best)[abs(project)<.03])
        print('Field / class tests',[(j,np.median(vis[mask,1])) for j,mask in enumerate([a[:,17]==0,a[:,17]==1,w[:,1]==1,w[:,1]==2])])
        print('without local correction',np.median(medians(w[:,-3:],days),0))
        print('Control lower tail',sum(null[:,2]<=central[1]),len(null))
    return ix,vis,pair(best),central,fwhm(central),pc,noise,days
