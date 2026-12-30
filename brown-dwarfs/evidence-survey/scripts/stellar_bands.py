"""Integrate narrow stellar aliases without treating the selected windows as priors.

The integrand includes the original conditional period-density correction
and stability cuts. Multiplying each integral by its share of the log-period
volume restores its contribution to the global evidence.
"""
from velocity_alias import *
import sample
from hashlib import sha256
bands={
    's16':('h72946','adapt',15.88,15.99),
    's32':('h72946','adapt',31.70,32.05),
    's80':('h72946','adapt',78.8,80.5),
    's94':('h72946','adapt',92.5,95.0),
    'y347':('all','main',338.,354.),
    'k32':('cal','main',32.26,32.67),
    'k97':('cal','main',96.,99.)}
# Seasonal HD 13724 variants use the same normalized prior and reduced
# fields as their own null. Existing orbit histories are reused when
# the original window limits match exactly.
variants={'cf':'clean','ys':'both','fx':'bothfix20','dr':'bothdrop1'}
regions={'32':(31.76,32.20),'347':(338.,354.),'142':(141.,144.)}
for prefix,setting in variants.items():
    for tail,ends in regions.items():bands[prefix+tail]=('hd13724',setting,*ends)
for ab,key in [('d09','drop09'),('d12','drop12'),('d13','drop13')]:
    for name in (['k32','k97'] if ab=='d13' else ['s16','s32','s80','s94']):
        hd,old,lo,hi=bands[name]
        bands[ab+name]=(hd,key,lo,hi)
def source(b):
    key,which,l,u=bands[b]
    return key,which,'13724' if key=='hd13724' else setup(key)[0],l,u
def position(b):
    _,_,_,l,u=source(b)
    return np.log(u/l)/np.log(100.)
def folderA(b):return 'rvbands/'+b
def idof(b,rep,j):
    return 304000000+int.from_bytes(sha256(('star_aliased_'+b).encode()).digest()[:3],'big')*100+10*rep+j
def init(b,rep):
    key,which,k,l,u=source(b)
    d=config_map(key,which,rep%3)
    d['win']=b
    return d
class Window(sample.Posterior):
    def __init__(self,m,h,scale=1.,preset='base',chart=None):
        super().__init__(m,h,scale,preset,chart=chart)
        assert h in ('A','AB')
        _,_,k,l,u=source(m.d['win']);assert k==m.k
        self.zero[0]=np.log(l);self.span[0]=np.log(u/l)
def model(b,rep):
    key,which,k,lo,hi=source(b)
    m=Model(k,data=init(b,rep))
    lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
    lib.set_hill(m.ptr,.4)
    return m
def inputA(b,rep,j):
    k=source(b)[2]
    target=idof(b,rep,j)
    c,=[it for it in list_results(k,j,[folderA(b)]) if it[1]['seed']==target]
    return c
def trial(b):
    m=model(b,0);q=position(b);k=source(b)[2]
    rows=[];rng=np.random.default_rng(idof(b,0,0))
    for h in ('A','AB'):
        w=Window(m,h)
        z=sample.Posterior(m,h,chart=w.chart)
        check=w.verify(128)
        u=rng.random((1024,w.dim))
        v=u.copy();v[:,m.nw]=(w.zero[0]+u[:,m.nw]*w.span[0]-z.zero[0])/z.span[0]
        L,x=w.batch(u,True);ll,y=z.batch(v,True)
        assert np.array_equal(np.isfinite(L),np.isfinite(ll))
        a=np.isfinite(L);assert a.sum()>10
        np.testing.assert_allclose(x[a],y[a],rtol=2.e-8,atol=1.e-6)
        np.testing.assert_allclose(L[a],ll[a],rtol=1.e-9,atol=2.e-5)
        rows.append(dict(hd=k,band=b,host=h,mass=q,n=a.sum(),maxdiff=np.max(abs(L[a]-ll[a])),jac=check))
    print(rows,flush=True)
    write('abcheck_'+b,rows)
def fit(b,r,slot,live):
    j=1+2*slot
    key,which,k,l,u=source(b);d=init(b,r)
    sample.Posterior=Window
    sample.run(k,j,idof(b,r,j),live+65*(r%3),['rwalk','rslice','rwalk'][r%3],
               [1.,.95,1.04][r%3],'base',None,folderA(b),.060,72,data=d,hill=.4)
    p,s=inputA(b,r,j)
    with np.load(p) as f:X=f['x'];M=f['meta'];W=probability(f['lw'])
    n=9 if k!='206893' else 16
    assert np.all((X[:,n]>=np.log(l))&(X[:,n]<=np.log(u)))
    data=dict(hd=k,key=key,case=which,band=b,rep=r,model=j,prior=position(b),lo=l,hi=u,
              n=len(W),ess=ess(W),logz=s['logz'],err=s['err'],seed=s['seed'],live=s['nlive'])
    for i,t in enumerate(HOSTS[j]):
        a=orbit_values(X,M,HOSTS[j],n,i)
        for v in ['p','m','K','alpha','e','i']:
            for y,z in zip(('05','16','50','84','95'),quant(a[v],W,(.05,.16,.5,.84,.95))):
                data[t+'_'+v+y]=z
    write('abfit_'+b+'_'+str(r)+'_'+str(j),[data])
if __name__=='__main__':
    _,t,menu,*args=sys.argv
    i=int(os.environ['SLURM_ARRAY_TASK_ID'])
    groups=menu.split(',')
    x,b=divmod(i,len(groups))
    if t=='check':trial(groups[b])
    else:
        assert t=='fit';r,j=divmod(x,2)
        fit(groups[b],r,j,int(args[0]))

