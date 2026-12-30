"""Known-waveform host discrimination at the observed cadences.

A matched stellar orbit gives EXACTLY the same B minus A as a B
satellite. It differs in A's absolute data and every c minus A epoch.
Here the waveform is specified in advance. No blind-search power can
be inferred from this calculation. A local linear fit is allowed to
absorb each signal separately under each hypothesis. All systems in
this script have no B velocity or B absolute data in their screen.
"""
import os,sys
keys='13724 19467 33632 174429 176535 112863 206505 206893 4747 984 190406 72946 182488 4113 42581 206893 4747'.split()
task=int(sys.argv[1])
k=keys[task]
os.environ['BD_LINKS']='flex' if task==7 else 'fringe' if task==8 else 'more' if task in [1,2,3,4,5,6,13,14] else 'normal'
from recovery import *
from scipy.special import ndtr,ndtri
from scipy.stats import qmc
from math import comb
def model():
    label='reference'
    if task==7:
        from replaced import replace,directory
        m=Model(k,data=replace())
        folders=[directory(k,'bracket',0)]
        label='replacement'
    elif task==8:
        from fringe import data,directory
        m=Model(k,data=data('before')[0]);folders=[directory('before','main','hill')]
        label='exclude'
    else:
        m=Model(k)
        folders=['supplement'] if task==0 else ['added'] if task in [1,2,3,14] else ['shortarc'] if task in [4,5,6] else ['main','slice']
    start=m.w0;h=''
    if k=='4113':
        from known4113 import published_start
        h='A';folders=['planet4113'];label='known'
        start=published_start(m)
        if isinstance(start,tuple):start=start[0]
    if k=='42581':label='wide_only'
    X,M,w,*_=load(k,HOSTS.index(h),folders,minruns=2)
    u=12 if m.known else 6
    s=np.array([quant(q,w,.50) for q in X[:,m.nw+7*len(h):].T])
    assert s.shape==(6+m.nj,)
    W,_=m.whiten(s)
    def resid(a):
        try:r=m.predict(a,h)[0]-m.y
        except ValueError:return np.full(len(W)+1,1.e6)
        return np.r_[W@r,(a[u]-m.d['ma'])/m.d['sma']]
    fit=least_squares(resid,start,x_scale='jac',max_nfev=900)
    assert fit.success,fit.message
    x=fit.x
    jac=derivative(lambda a:m.predict(a,h)[0],x)
    A=np.c_[jac,m.A];A=np.vstack([A,np.eye(A.shape[1])[u]])
    C=block_diag(m.covariance(s),np.array([[float(m.d['sma'])**2]]))
    keep=np.r_[m.keep,True]
    return m,x,h,A,C,keep,label,fit.fun@fit.fun
def metric(vals,U):
    # residualize on the original tangent. Squared distance in unit noise.
    y=vals-(vals@U)@U.T
    return np.einsum('ij,ij->i',y,y)
def projections(m,A,C,keep):
    group=np.r_[np.where(np.repeat(m.d['bb'],2),0,8),np.ones(m.ng,int),
                np.full(m.nh,2),np.full(m.nr,4),0]
    b=15 if m.known else 7
    pars={}
    for j in range(b+1):
        ids=np.flatnonzero(keep&((group==0)|((j&group)>0)))
        W=chol(C[np.ix_(ids,ids)])
        D=W@A[ids];U=basis(D)
        assert np.max(np.abs(U.T@U-np.eye(U.shape[1])))<1.e-7
        pars[j]=ids,W,D,U
    return pars
def signals(m,x,h,P,q):
    ma,mb,mc,plx=m.predict(x,h)[1][4:8]
    ratio=(ma*MJ/mb)**(2./3.)
    d=m.d;n=len(q);Z=np.zeros((n,m.N+1));B=Z.copy()
    prec=0.
    for i in range(0,n,128):
        sl=slice(i,i+128);u=q[sl]
        o=np.c_[np.full(len(u),np.log(P)),np.full(len(u),np.log(1./mb)),
                .8*u[:,0],2.*u[:,1]-1.,2.*np.pi*u[:,2:]]
        z=additional(np.r_[d['ti'],d['tg'],d['tr']]-m.ref,o,mb/MJ,plx,False)
        j=2*m.ni;r=j+m.ng+m.nh
        Z[sl,:j]=z[:,:m.ni,:2].reshape(len(u),j)
        Z[sl,j:r]=-np.einsum('ijk,jk->ij',z[:,m.ni:m.ni+m.ng+m.nh,:2],d['H'][:,:2])
        Z[sl,r:-1]=-z[:,m.ni+m.ng+m.nh:,2]
        B[sl,:j]=Z[sl,:j]*np.repeat(d['bb'],2)
        if i==0:
            v=m.predict(x,h)[0]
            for l in range(4):
                a=o[l].copy();a[1]=np.log(ratio)
                za=m.predict(np.r_[x,a],h+'A')[0]-v
                zb=m.predict(np.r_[x,o[l]],h+'B')[0]-v
                prec=max(prec,abs(za-Z[l,:-1]).max(),abs(zb-B[l,:-1]).max())
            assert prec<1.e-6,prec
    return Z,B,ratio,prec
def analyse(A,B,pars):
    b=len(pars)-1
    v=A-B
    cost=[];e=0.
    for s,(ids,W,design,U) in pars.items():
        y=v[:,ids]@W.T
        d=metric(y,U)
        if s in (b,0):
            # Independent least squares, truncated to the supported tangent.
            x=design/np.maximum(np.linalg.norm(design,axis=0),1.e-18)
            beta=np.linalg.lstsq(x,y[:5].T,rcond=2.e-9)[0]
            direct=((y[:5].T-x@beta)**2).sum(0)
            e=max(e,np.max(abs(d[:5]-direct)/np.maximum(1.,direct)))
        cost.append(d)
    assert e<1.e-5,e
    assert cost[0].max()==0.
    cost=np.array(cost)
    d2=cost[b]
    inc=np.zeros((4,len(A)))
    n=4 if b==15 else 3
    for j in range(n):
        bit=1<<j
        for s in range(b+1):
            if s&bit:continue
            gain=cost[s+bit]-cost[s]
            assert (gain>=-1.e-5*np.maximum(1.,d2)).all(),gain.min()
            inc[j]+=gain/(n*comb(n-1,bin(s).count('1')))
    np.testing.assert_allclose(inc.sum(0),d2,rtol=1.e-7,atol=1.e-8)
    return cost,inc,metric(A[:,ids]@W.T,U),metric(B[:,ids]@W.T,U),e
def main(smoke):
    m,x,h,A,C,keep,label,chi=model()
    p=projections(m,A,C,keep)
    par=m.predict(x,h)[1];ma,mb,mc,plx=par[4:8]
    hill=par[0]*(1.-par[1])*(mb/(3.*(ma*MJ+mc)))**(1./3.)
    q=qmc.Sobol(5,scramble=True,seed=367858).random_base2(6 if smoke else 11)
    res=[];masks=[]
    for P in ([100.,500.] if smoke else [10.,20.,50.,100.,171.11,182.625,277.59,365.25,500.,750.,900.,1000.]):
        a,b,r,err=signals(m,x,h,P,q)
        cost,inc,dA,dB,e=analyse(a,b,p)
        axis=(mb/MJ*(P/YR)**2)**(1./3.)
        common=dict(hd=k,task=task,version=label,period=P,n=len(q),ma=ma,mb=mb,plx=plx,
                    mass_ratio=r,chisq=chi,orbit_max=err,projection_rel=e,
                    b_inside=np.mean(axis*(1.+.8*q[:,0])<.4*hill),
                    a_inside=np.mean((ma*(P/YR)**2)**(1./3.)*(1.+.8*q[:,0])<.30*(par[2]*(1.-par[3]) if m.known else par[0]*(1.-par[1]))))
        for j,d in enumerate(cost):
            masks.append(dict(**common,mask=j,mean_d2=d.mean(),med_d2=np.median(d),accuracy_04=ndtr(.2*np.sqrt(d)).mean()))
        for mass in [.05,.1,.2,.4,.7,1.,1.5,2.]:
            u=dict(**common,mass=mass,mass_A=r*mass,alpha_muas=1000.*plx*axis*mass/mb,
                   admissible=int(.03<=mass*r<=13 and .001<=mass/mb<=.10))
            for i,y in enumerate(inc):u['share_'+['Gaia','Hip','RVA','relC'][i]]=y.mean()/cost[-1].mean()
            for name,z in [('A0',dA),('B0',dB),('AB',cost[-1]),('Gaia',cost[1]),('Hip',cost[2]),('RVA',cost[4]),('abs',cost[3]),('sky',cost[3+8] if m.known else cost[3])]:
                d=mass*np.sqrt(np.maximum(z,0.))
                assert np.isfinite(d).all()
                cp=ndtr(.5*d)
                u[name+'_acc']=cp.mean()
                u[name+'_power']=ndtr(d-ndtri(.99)).mean()
                u[name+'_d50']=np.median(d)
                u[name+'_tight']=np.mean(cp>.95)
                u[name+'_err']=np.std(cp.reshape(4,-1).mean(1))/2.
            res.append(u)
        print(k,P,res[-3]['AB_acc'],res[-3]['B0_power'],err,e,flush=True)
    prefix='known_test' if smoke else 'known_wave'
    write(prefix+'_%02d'%task,res)
    write(prefix+'_mask_%02d'%task,masks)
if __name__=='__main__':main(len(sys.argv)>2)
