"""Direct constrained-prior fits for HD 4747 and audit of the period-prior normalization."""
from draws import *
from cases import case_data
from sample import run
import sys
def options():
    opts=[]
    for f in [.4,.7]:
        for preset in ['base','coldG']:
            for j in ([1,2,3] if f==.4 else [2]):
                opts.append((f,preset,j,0.))
    for t in [59802.384,60146.341]:
        for j in [1,2]:
            opts.append((.4,'coldG',j,t))
    for f in [.4,.7]:opts.append((f,'binary',2,0.))
    return opts
def validate():
    lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None
    rows=[]
    for k in ['4747','206893','190406','72946']:
        for j in [1,2,3,4]:
            m=Model(k);h=HOSTS[j];x,M,w,z,*_=load(k,j,['main']);ii=resamp(w,512,np.random.default_rng(9917+j))
            X,Y=x[ii],M[ii];pre=m.batch(X,h)[0]
            for f in [.4,.7]:
                lib.set_hill(m.ptr,f);after=m.batch(X,h)[0]
                shift=np.zeros(len(X));ok=np.ones(len(X),bool)
                for i,t in enumerate(h):
                    d=orbit_values(X,Y,h,m.nw,i)
                    limit=np.minimum(1000.,d['pmax']*((f/.4)**1.5 if t=='B' else 1.))
                    ok&=d['p']<=limit
                    shift+=np.log(np.log(100.)/np.maximum(1.e-8,np.log(limit/10.)))
                assert np.all((after>-1.e90)==ok)
                r=max(abs(after[ok]-pre[ok]-shift[ok]))
                assert r<2.e-8
                rows.append(dict(hd=k,model=j,hill=f,n=len(ok),pass_count=ok.sum(),max_logerr=r))
    write('physical_check',rows)
def fit(i):
    n=len(options());f,p,j,t=options()[i%n];rep=i//n
    k='4747';name='hill%02d'%(i%n)
    d=case_data(k,name,t)
    run(k,j,912200+i,600+110*rep,'rwalk' if not rep else 'rslice',
        1.-.09*rep,p,None,name,.06,78,d,hill=f)
def summary():
    out=[]
    for i,(f,p,j,t) in enumerate(options()):
        k='4747';m=Model(k);h=HOSTS[j];folder='hill%02d'%i
        X,M,w,z,Z,E=load(k,j,[folder],minruns=2)
        null='inflate'+str(int(t)) if t else ('coldG' if p=='coldG' else 'final')
        s=read('case_'+null+'_logz' if null!='final' else 'final_logz')
        ref=float(next(r for r in s if r['hd']==k and r['model']=='0')['logz'])
        r=dict(hd=k,folder=folder,hill=f,preset=p,model=j,outlier=t,logZ=z,logZ0=ref,delta=z-ref,z1=Z[0],z2=Z[1],
                spread=np.ptp(Z),nom_err=np.linalg.norm(E)/len(Z),ess=ess(w),g_mas=quant(X[:,m.nw+7*len(h)],w,.5))
        if 'B' in h:
            a=orbit_values(X,M,h,m.nw,h.index('B'))
            assert np.all(a['apo']<=a['limit']*(f/.4)+1.e-9)
            for field in ('p','m','q','apo','e','K','alpha'):
                for key,value in zip(['16','50','84'],quant(a[field],w,[.16,.5,.84])):r[field+key]=value
        out.append(r)
    write('physical',out)
if __name__=='__main__':
    a=sys.argv[1]
    if a=='test':validate()
    elif a=='summary':summary()
    else:fit(int(a))

