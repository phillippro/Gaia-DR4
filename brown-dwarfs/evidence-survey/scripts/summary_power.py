"""Analytic discrimination of a specified relative waveform by the
absolute astrometry at the observed scan times. No fitted residuals
and no orbital detection threshold are used. The wide orbit is fixed.
"""
from compressed import *
from scipy.special import ndtr,ndtri
from scipy.stats import qmc
from types import SimpleNamespace
import csv
periods=(10.,20.,30.,50.,72.,100.,121.,169.45,200.,277.59,300.,365.25,470.,500.,540.,700.,900.)
products=['single','curve','pitch','early','series','raw','harmonic']
def source(k):
    if k.isdigit():
        x=config(k);N=int(x['ng'])
        d={i:x[i] for i in ('tg','H','pf','Cg','ma','ref')}
    else:
        path=k if k!='hip64892' else k+'J'
        with np.load(D/'young'/'data'/(path+'.npz')) as x:
            ij=[np.flatnonzero(x['category']==j) for j in (2,3)]
            ix=np.concatenate(ij);N=len(ij[0])
            d=dict(tg=x['t'][ix],H=x['H'][ix,:5],pf=x['pf'][ix],ma=float(x['ma']),
                   ref=float(x['tref']),Cg=x['C'][np.ix_(ix,ix)])
    t=d['tg']
    assert np.all(np.diff(t[:N])>=0) and np.all(d['H'][N:,4]==0)
    return SimpleNamespace(k=k,ng=N,nh=len(t)-N,d=d,group=np.cumsum(np.r_[0,np.diff(t[:N])>4.]))
def signal(m,P,U):
    # Unit angular semimajor axis in microarcseconds.
    H=m.d['H'];dt=m.d['tg']-m.d['ref']
    e=.8*U[:,0,None];ci=2*U[:,1,None]-1.
    O,w,phi=2.*np.pi*U[:,2:].T[:,:,None]
    t=dt[None,:]*2.*np.pi/P+phi
    M=(t+np.pi)%(2.*np.pi)-np.pi
    E=M.copy()
    for i in range(10):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    assert abs(E-e*np.sin(E)-M).max()<1.e-10
    u=np.cos(E)-e;v=np.sin(E)*np.sqrt(1.-e**2)
    X=np.cos(w)*u-np.sin(w)*v;Y=ci*(np.sin(w)*u+np.cos(w)*v)
    East=np.sin(O)*X+np.cos(O)*Y;North=np.cos(O)*X-np.sin(O)*Y
    return .001*(East*H[:,0]+North*H[:,1])
def confirm(m,P,Z,S):
    if m.k not in IDs:return 0.
    b=Model(m.k);x=b.w0
    r=b.predict(x)[0][b.acol];errs=[]
    for u,v in zip(Z[:4],S[:4]):
        a=np.r_[np.log(P),np.log(1.),.80*u[0],2*u[1]-1.,2.*np.pi*u[2:]]
        y,o,_=b.predict(np.r_[x,a],'A')
        errs.append(np.max(abs((r-y[b.acol])/(1.e3*o[10])-v)))
    assert max(errs)<2.e-9
    return max(errs)
def projector(m,tag,hip,J):
    # Whiten then fit constant position, proper motion, colour and
    # parallax. After projecting these directions out, the remaining
    # subspace directly measures the known orbit. Keep correlations
    # between summaries spanning overlapping groups of Gaia scans.
    P,D0,U,Q,x=make(m,tag)
    G=Q/np.sqrt(1.+J**2*x)[:,None]
    B=chol(m.d['Cg'][m.ng:,m.ng:]) if hip and m.nh else np.empty((0,m.nh))
    W=block_diag(G,B) if m.nh else G
    H=np.c_[m.d['H'],m.d['pf']]
    Q0=np.linalg.qr(W@H,mode='complete')[0]
    r=np.linalg.matrix_rank(W@H)
    assert r==6
    V=Q0[:,r:].T@W
    assert np.max(abs(V@H),initial=0.)<1.e-6
    return V,len(P)
def info(D2):
    d=np.sqrt(np.maximum(0.,D2))
    rec={}
    q=np.quantile(d,[.05,.5,.95])
    for k,v in zip(['05','50','95'],q):rec['d_'+k]=v
    if q[1]>1.e-8:
        rec['amp95']=2.*ndtri(.95)/q[1]
        rec['amp90power']=(ndtri(.99)+ndtri(.9))/q[1]
    for a in [30,50,100,150]:
        cp=ndtr(.5*a*d)
        rec['acc%d'%a]=np.mean(cp)
        rec['power%d'%a]=ndtr(a*d-ndtri(.99)).mean()
        rec['acc%d_se'%a]=np.std(cp.reshape(4,-1).mean(1),ddof=1)/2.
    return rec
def run(i,n,check):
    with (D/'results'/'all_targets.csv').open() as f:a=list(csv.DictReader(f))[i]
    k=a['id'];m=source(k);assert int(a['GaiaA'])==m.ng
    ref=14091972+9901*i
    U=np.vstack([qmc.Sobol(5,scramble=True,seed=ref+j).random_base2(n) for j in range(4)])
    out=[]
    test_periods=periods if not check else (169.45,500.)
    weights=(.03,.08) if i in (0,1,2,3,5,6) else (.03,)
    projs={(tag,h,u):projector(m,tag,h,u) for tag in products for h in range(2 if m.nh else 1)for u in weights}
    for P in test_periods:
        S=np.vstack([signal(m,P,v) for v in np.array_split(U,max(1,len(U)//512))])
        err=confirm(m,P,U,S)
        mats={key:np.square(S@V.T).sum(1) for key,(V,R) in projs.items()}
        for (tag,h,j),z in mats.items():
            top=mats['raw',h,j]
            assert np.max(z-top)<1.e-8
            if tag=='series':assert np.min(z-np.maximum(mats['single',h,j],mats['early',h,j]))>-1.e-8
            if tag=='single' and not h:assert not z.any()
            if tag=='pitch':assert np.min(z-mats['curve',h,j])>-1.e-8
            q=np.divide(z,top,out=np.zeros_like(z),where=top>1.e-15)
            r=dict(key=k,period=P,mode=tag,hip=h,block_mas=j,n=len(U),N=m.ng,rank=projs[tag,h,j][1],nhip=h*m.nh,
                   angular_err=err,seed=ref,**info(z))
            for l,x in zip(('05','50','95'),np.quantile(q,[.05,.5,.95])):r['fraction'+l]=x
            r['mean_ratio']=np.mean(z)/np.mean(top)
            # An illustrative conversion at the fixed mass and distance
            # in the original screen. No survival prior or mass cut here.
            MA=float(m.d['ma'])*MJ;MB=float(a['MB']);plx=float(a['plx'])
            r.update(MA=MA/MJ,MB=MB,parallax=plx)
            for p,v in [('A',MA),('B',MB)]:
                f=1000.*plx*(P/YR)**(2./3.)/(v**(2./3.)*MJ**(1./3.))
                r['m'+p+'100']=100./f
                if 'amp95' in r:r['m'+p+'95']=r['amp95']/f
            out.append(r)
    print(i,k,len(out),max(v['angular_err'] for v in out),flush=True)
    write('comp_power_'+('short_' if check else 'full_')+k,out)
if __name__=='__main__':
    if len(sys.argv)>1:
        for k in sys.argv[1:]:run(int(k),5,True)
    else:run(int(os.environ['SLURM_ARRAY_TASK_ID']),10,False)
