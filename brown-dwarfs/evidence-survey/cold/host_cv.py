"""Prediction and signal transmission tests in a resolved host.

The image linearization and robust weights are frozen for all models.
Include both the previously selected period and a fresh full search on
the training subset. Hold out whole groups and compare predictions on
the same detector data, with the same covariance for each optical choice.
"""
from host_search import *
from scipy.linalg import eigvalsh
def waveform():
    y=next(z for z in rd(WIN/'hScan/search_h30_fixed_base.csv')if z['side']=='2')
    return float(y['P']),np.array([float(y['x'+str(i)])for i in range(4)])
def setup(a,model,case):
    return template(a.code,model,case,source=a)
def testgroups(r):
    z={'all':np.ones(r.n,bool)}
    # Assignment by observing epoch and by scan azimuth, not CCD number.
    for span in [3.,14.,30.,60.]:
        j=np.unique(np.floor(r.t/span),return_inverse=True)[1]
        for i in range(4):z[f'day{int(span)}_{i}']=j%4!=i
    u=np.arctan2(*r.U.T)/np.pi%1.
    f=np.floor(16.*u).astype(int)
    g=np.floor(4.*u).astype(int)
    s=np.floor((r.t-min(r.t))*4./(np.ptp(r.t)+1.e-7)).astype(int)
    for i in range(4):
        z[f'angle_{i}']=f%4!=i
        z[f'sector_{i}']=g!=i
        z[f'season_{i}']=s!=i
    return z
def fit1(y,P,xx=None,limit=13.,mass=125.):
    if xx is None:
        w=spot(y,1,P,mass,limit)
        xx=np.array([w['x'+str(i)] for i in range(4)])
    de,z,zero,raw,shift=y.compare(1,1./P,xx)
    return dict(P=P,axis=np.linalg.norm(xx.reshape(2,2),2),**{'x'+str(i):v for i,v in enumerate(xx)}),de,zero,raw,shift
def attenuate(r,ref,P,x):
    y=Subset(r,'joint')
    h=harmonic(y.t,y.U,1./P)[0]
    H0=h.T@ref.b[1][1]@h
    H=h.T@y.b[1][1]@h
    s=eigvalsh(H,H0)
    assert s.max()<1.00001 and s.min()>0.
    g=-h.T@y.b[1][0]
    return dict(min_retention=min(s),max_retention=max(s),avg_retention=np.trace(H)/np.trace(H0),
                injected=x@H@x,baseline=x@H0@x,retained=(x@H@x)/(x@H0@x),
                best_factor=(x@g)/(x@H@x),observed=2.*x@g-x@H@x,free=g@np.linalg.solve(H,g))

def run(tag,code,model,case,broad,step):
    a=host(code);r=setup(a,model,case)
    ref=Subset(setup(a,model,'base'),'joint')
    P,x=waveform()
    root=dict(tag=tag,code=code,model=model,setup=case)
    checks=[]
    for l,p in [('peak',P),('alias',81.50624942),('year',Y/4.),('short',19.357)]:
        xx=x*(p/P)**(2./3.)
        checks.append(dict(**root,sample=l,P=p,**attenuate(r,ref,p,xx)))
    path=WIN/tag;path.mkdir(exist_ok=True)
    stem=f'{code}_{model}_{case}.csv'
    save(path/('retain_'+stem),checks)
    rows=[];vis=[]
    for fold,keep in testgroups(r).items():
        y=Subset(r,'joint',keep)
        label=dict(**root,fold=fold,rank=y.rank,cols=y.m,ntrain=y.n,ntest=sum(~keep))
        opts=[('null',P,np.zeros(4)),('known',P,None)]
        if broad:
            search=select(y,1,125.,13.,step,True)[0][0]
            opts.append(('blind',search['P'],np.array([search['x'+str(i)]for i in range(4)])))
        for mode,period,m in opts:
            z,delta,zero,raw,shift=fit1(y,period,m)
            gain=raw-zero+delta
            extra=shift>raw
            row=dict(**label,mode=mode,**z,training=sum(gain[keep]),testing=sum(gain[~keep]),
                training_orbit=sum(delta[keep]),testing_orbit=sum(delta[~keep]),
                wins=sum(gain[~keep]>0.),orbit_wins=sum(delta[~keep]>0.),
                extrapolation=sum(extra[~keep]),relative=max(shift[~keep]/raw[~keep],default=0.))
            rows.append(row)
            if fold=='all':
                print(case,model,mode,y.rank,y.m,period,row['training'],row['training_orbit'],flush=True)
            if fold!='all':
                for j in np.flatnonzero(~keep):
                    vis.append(dict(**root,fold=fold,mode=mode,tid=r.a.q.ids[j],gain=gain[j],orbit=delta[j],
                                    extrapolate=int(extra[j]),raw=raw[j]))
        del y
    save(path/('fit_'+stem),rows);save(path/('test_'+stem),vis)
if __name__=='__main__':
    tag,codes,models,cases,broad,step=sys.argv[1:7]
    jobs=list(product(codes.split(','),models.split(','),cases.split(',')))
    run(tag,*jobs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(broad),int(step))
