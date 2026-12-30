"""Independent activity indicators, velocity nuisance regressions and red-noise checks.

Keep the full covariance in time and project the same instrument constants.
Integrate normal priors on activity correlations by a low-rank update. Also
test a damped oscillator with period fixed at the published rotation estimate.
The deliberately tuned 18.88 day control oscillator is diagnostic only.
Evaluate only as corrections of the existing fits and report effective sample
size, largest weight, replicate spread, and sensitivity to an eccentricity prior.
"""
from short4747 import *
import time
from scipy.linalg import solve_triangular
from scipy.special import logsumexp
from collections import defaultdict
def dat(fn):
    with open(D/'inputs'/(fn+'.csv')) as f:return list(csv.DictReader(f))
def observed(d):
    r=dat('activity4747')
    g=d['ins'][d['ii']]!='Gaia'
    t=d['tr'][g];ii=d['ii'][g]
    v={k:np.full(len(t),np.nan) for k in ('S','Halpha','NZP','RHKp','BIS','FWHM','contrast')}
    assert len(t)==len(r)
    for i,u in enumerate(t):
        q=[a for a in r if a['inst']==d['ins'][ii[i]] and abs(float(a['t'])-u)<1.e-7]
        assert len(q)==1
        for k in v:
            if q[0].get(k):v[k][i]=float(q[0][k])
    return t,ii,v,g
def channels(i,v):
    designs=[];rows=[];tags=[]
    for label,a in v.items():
        for k in sorted(set(i)):
            ok=np.isfinite(a)&(i==k);n=ok.sum()
            if n<7:continue
            x=a[ok];center=np.median(x)
            sd=max(np.median(abs(x-center))*1.4826,.3*np.std(x))
            if not sd>0.:continue
            b=np.zeros(len(a));b[ok]=np.clip((x-center)/sd,-4.,4.)
            designs.append(b);tags.append(label)
            rows.append(dict(index=k,key=label,n=n,missing=(i==k).sum()-n,center=center,sd=sd,clipped=(abs(b)>=4.).sum()))
    zz=np.stack(designs,axis=1)
    return {label:np.ascontiguousarray(zz[:,np.isin(tags,keys)]) for label,keys in [
        ('basic',['S','BIS']),('line',['RHKp','BIS','FWHM','contrast']),('full',['S','Halpha','RHKp','BIS','FWHM','contrast']),
        ('zero',['NZP'])]},rows
def basecov(m,g):
    d=m.d;t=d['tr'][g];ii=d['ii'][g];e=d['er'][g];dt=np.abs(t[:,None]-t)
    F=m.offset[g];F=F[:,F.sum(0)>0.]
    def C(s):
        a=s[6:][ii]**2
        return s[3]*mat*a[:,None]+np.diag(e*e+(1.-s[3])*a)
    mat=np.exp(-dt/10.)*(ii[:,None]==ii)
    return C,F
def regularized(V,F,d):
    mat=solve_triangular(np.linalg.cholesky(V),np.c_[F,d],lower=True,check_finite=False)
    U,R=np.linalg.qr(mat[:,:-1]);x=mat[:,-1]
    r=x-U@(U.T@x)
    return -.5*(np.linalg.slogdet(V)[1]+2*np.log(abs(np.diag(R))).sum()+r@r)
def calc(V,F,r):
    L=np.linalg.cholesky(V)
    B=solve_triangular(L,np.eye(len(L)),lower=True,check_finite=False)
    c,R=np.linalg.qr(B@F)
    W=B-c@(c.T@B)
    y=W@r
    return W,y,-.5*(2*(np.log(abs(np.diag(R))).sum()+np.log(np.diag(L)).sum())+y@y)
def tasklist():
    return [(0,-1),(2,-1)]+[(j,u) for j in (1,3) for u in range(5)]
def shifts(task,n=3072):
    which,rep=divmod(task,2)
    j,b=tasklist()[which];h=HOSTS[j];d=prepare('season')
    folder0='scale%02d'%(20+j) if b<0 else folder('season',b)
    path,info=list(list_results(K,j,[folder0]))[rep]
    seed=932251+task;rng=np.random.default_rng(seed)
    with np.load(path) as z:ix=resamp(probability(z['lw']),n,rng);X=z['x'][ix]
    t,ids,indices,g=observed(d);m=Model(K,data=d)
    C,F=basecov(m,g);mat,rows=channels(ids,indices)
    if task==0:write('indicator_columns',rows)
    dt=abs(t[:,None]-t);T={}
    for p in [27.7,18.88256]:
        T[p]=np.exp(-dt/(3*p))*np.cos(2*np.pi*dt/p)
    vels=np.vstack([predict(m,X[q:q+256],h,t)[1][:,:,2] for q in range(0,n,256)])
    rv=d['yr'][g];end=m.nw+len(h)*7
    out=defaultdict(list)
    err=0.;check=0.;start=time.time()
    for a,x in enumerate(X):
        V=C(x[end:]);r=rv-vels[a]
        W,white,L0=calc(V,F,r)
        out['old'].append(0.)
        for label,A in mat.items():
            Z=W@A;Q=Z.T@Z;k=Z.T@white
            for sigma in ([1.,3.,6.] if label!='zero' else [1.]):
                H=np.eye(len(k))+sigma**2*Q
                value=.5*(sigma**2*k@np.linalg.solve(H,k)-np.linalg.slogdet(H)[1])
                out[label+str(int(sigma))].append(value)
                if a<4:
                    q=regularized(V+sigma**2*(A@A.T),F,r)-L0
                    err=max(err,abs(value-q));assert err<1.e-7,(label,err)
        for period,K0 in T.items():
            for sd in [1.5,3.]:
                H=V+K0*sd**2
                w0,r1,value=calc(H,F,r)
                out['osc_%g_%g'%(period,sd)].append(value-L0)
                if a<3:assert abs(regularized(H,F,r)-value)<1.e-7
        if a<4:
            y=m.predict(x[:end],h)[0][m.rcol][g]
            check=max(check,max(abs(y-vels[a])));assert check<1.e-6
            assert abs(regularized(V,F,r)-L0)<1.e-7
    rows=[]
    for key,values in out.items():
        for beta in [0,1]:
            ell=np.array(values)
            if beta and 'A' in h:
                e=X[:,m.nw+2]
                ell+=np.log(3.*.8*(1.-e)**2/(1.-.2**3))
            a=logsumexp(ell)-np.log(n);w=probability(ell)
            q=dict(model=j,bin=b,rep=rep,source=info['seed'],seed=seed,activity=key,beta=beta,n=n,ess=ess(w),maxweight=max(w),
               delta=a,logz=info['logz']+a,err=err,verify=check,logvol=np.log(np.log(edges[b+1]/edges[b])/np.log(100.)) if b>=0 else 0.,
               chunk_se=np.std([logsumexp(t)-np.log(len(t)) for t in np.array_split(ell,8)],ddof=1)/np.sqrt(8),seconds=time.time()-start)
            if 'A' in h:
                p=np.exp(X[:,m.nw]);q.update(p1888=w@(abs(p-18.88256)<.01),e50=quant(X[:,m.nw+2],w,.5))
            rows.append(q)
    write('stellar_shift_%02d'%task,rows)
    print(task,len(rows),err,check,round(time.time()-start,1),flush=True)
def summary():
    r=sum([read('stellar_shift_%02d'%i) for i in range(len(tasklist())*2)],[])
    out=[]
    for key,e in sorted(set((q['activity'],q['beta']) for q in r)):
        sub=[q for q in r if q['activity']==key and q['beta']==e]
        for iteration in [0,1,-1]:
            groups=defaultdict(list)
            for q in sub:
                if iteration>=0 and int(q['rep'])!=iteration:continue
                groups[int(q['model']),int(q['bin'])].append(q)
            assert len(groups)==12
            L={};p={};mass={};Min={}
            for name,v in groups.items():
                assert len(v)==(2 if iteration<0 else 1)
                z=np.array([float(a['logz'])+float(a['logvol']) for a in v])
                L[name]=logsumexp(z)-np.log(len(z))
                p[name]=probability(z)@np.array([float(a.get('p1888') or 0.) for a in v])
                Min[name]=min(float(q['ess']) for q in v)
            for j in range(4):mass[j]=logsumexp([v for (h,b),v in L.items() if h==j])
            row=dict(activity=key,beta=e,rep=iteration,lnZ0=mass[0],A0=mass[1]-mass[0],B0=mass[2]-mass[0],AB_A=mass[3]-mass[1],
                AB_B=mass[3]-mass[2],lnMix=np.logaddexp(mass[2],mass[3])-np.logaddexp(mass[0],mass[1]),
                ESS_min=min(Min.values()),ESS0=Min[0,-1],ESS1888=Min[1,1],ESSB=Min[2,-1])
            for j,var in [(1,'A'),(3,'AB')]:
                row[var+'_mass1888']=np.exp(L[j,1]-mass[j])*p[j,1]
                row[var+'_gain1888']=L[j,1]-mass[j-1]
            out.append(row)
    write('stellar_activity',out)
if __name__=='__main__':
    if sys.argv[1]=='summary':summary()
    else:shifts(*map(int,sys.argv[1:]))
