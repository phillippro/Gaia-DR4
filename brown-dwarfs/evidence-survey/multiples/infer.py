"""Compute conditional model evidences, with untouched Gaia data and shared priors."""
from projected import *
import time,sys
from scipy.special import logsumexp
def file(sys,tag,j,rep):return 'orbit_%s_%s_%d_%d'%(sys,tag,j,rep)
def parameters(m,x,y):
    d=dict(zip(m.names,x.T));d.update(dict(zip(LABELS+EXTRA,y.T)))
    d['inc0']=np.degrees(np.arccos(np.clip(d['cosi0'],-1,1)))
    d['a0']=d['alpha0']/d['pi'];d['a0true']=d['a0']*d.get('Kscale',1.)
    d['aRel']=(d['MA']*(d['P0']/Y)**2)**(1/3)
    d['fmin']=d['a0true']/d['aRel']
    d['mAb']=d['MA']*d['fmin']*MJ
    d['beta']=d['fmin']-d['a0']/d['aRel']
    mu=(np.array([col(m.src,k)[1]-col(m.src,k)[0] for k in ['pmra','pmdec']]))
    d['sky_speed']=np.hypot(mu[0]+d['dxB']-d['dxA'],mu[1]+d['dyB']-d['dyA'])/d['pi']
    d['wide_sep']=np.linalg.norm(m.ab)/d['pi']
    d['ratio2']=d['sky_speed']**2*d['wide_sep']/(2*TAU**2*(d['MA']+d['MB']+(d['mA']+d['mB'])/MJ))
    d['bound_possible']=((d['ratio2']<np.sqrt(1.-d.get('depth',0.)**2))).astype(float)
    if 'PB' in d:
        d['aB']=(d['MB']*(1+d['qB'])*(d['PB']/Y)**2)**(1/3)
    return d
def run(sys,tag,j,rep,live):
    import dynesty
    t=time.time();OUT.mkdir(exist_ok=True,parents=True)
    m=Fit(sys,tag,j)
    seed=587184+100000*NAMES.index(sys)+1000*TAGS.index(tag)+40*j+rep
    def report(r,it,count,**kw):
        if it%2000==0:print('iter',it,count,r.logz,r.delta_logz,time.time()-t,flush=True)
    opts={'sample':'rslice','slices':8} if rep%3==1 else {'sample':'rwalk','walks':59+10*(rep%3)}
    print(sys,tag,j,rep,live,m.dim,opts,seed,flush=True)
    ns=dynesty.NestedSampler(m,m.transform,m.dim,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**opts)
    ns.run_nested(dlogz=.055,print_progress=True,print_func=report)
    s=ns.results
    lw=s.logwt-logsumexp(s.logwt)
    mask=lw>-56.
    x=s.samples[mask];u=s.samples_u[mask];L=s.logl[mask]
    w=np.exp(lw[mask]);assert abs(w.sum()-1)<1.e-8
    y=np.stack([m.result(i)[1] for i in x])
    assert np.max(abs(y[:,6]+y[:,19]-L))<2.e-8
    g=parameters(m,x,y)
    name=file(sys,tag,j,rep)
    row=dict(pair=sys,tag=tag,model=j,hypothesis=BASE[j],rep=rep,seed=seed,nlive=live,method=opts['sample'],
             dim=m.dim,calls=s.ncall.sum(),seconds=time.time()-t,logz=s.logz[-1],error=s.logzerr[-1],ess=1./(w@w),
             lnmax=max(L),n0=len(m.dat[0]['y']),n1=len(m.dat[1]['y']),images=len(m.dat[2]['y'])//2 if len(m.dat)>2 else 0,
             rv=sum(map(len,m.rv)),pBound=w@g['bound_possible'],pNode=w@g['pnode'],unnormal=sum(w*(g['fmin']>.5)))
    for k,r in g.items():
        if np.any(r):row.update({k+'_'+a:z for a,z in zip(('05','16','50','84','95'),quant(r,w))})
    np.savez_compressed(OUT/(name+'.npz'),x=x,u=u,w=w,ll=L,y=y[:,:35],logz=s.logz[-1],seed=seed)
    save(R/(name+'.csv'),[row])
    print(name,row['logz'],row['error'],row['ess'],row['seconds'],flush=True)
if __name__=='__main__':
    a,b,c=(s.split(',') for s in sys.argv[1:4]);i,n,r0=map(int,sys.argv[4:])
    r,t=divmod(i,len(a)*len(b)*len(c));i,j=divmod(t,len(c));k,h=divmod(i,len(b))
    run(a[k],b[h],int(c[j]),r0+r,n+r*45)
