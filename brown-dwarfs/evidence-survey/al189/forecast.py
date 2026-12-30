"""Observable binary signatures, conditional on an orbital explanation for AL 189 B.
Use absolute velocity differences and split magnitudes because there is no
line-of-sight sign constraint for this component. Times in nominal TCB days.
"""
from fit import *
from check import orbit
from datetime import date
from scipy.special import ndtr,ndtri
CASES=[('base',4,4),('bright',4,3),('plus',4,3),('wide',4,3),('strict',4,3),('gaia',4,4),('base',5,4)]
DATES=[date(y,m,15) for y in range(2027,2030) for m in range(1,13)]
T=np.array([(u-date(2000,1,1)).days+2451544.5-JD for u in DATES])
def calc(x,pi):
    p,e,phase,c,O,w,M,q=x[:,None,:].transpose(2,0,1)
    a=(M*(1.+q)*(p/YEAR)**2)**(1./3.)
    mu=q/(1.+q)
    R=(phase+TAU*T/p)%TAU
    U=R+e*np.sin(R)
    for i in range(10):
        U-=(U-e*np.sin(U)-R)/(1.-e*np.cos(U))
    assert abs(U-e*np.sin(U)-R).max()<1.e-12
    A=np.cos(U)-e
    B=np.sqrt(1.-e**2)*np.sin(U)
    east=np.cos(w)*A-np.sin(w)*B
    north=c*(np.sin(w)*A+np.cos(w)*B)
    rho=np.hypot(east,north)*a*pi[:,None]
    V=KV*TAU/p*a*mu*np.sqrt(1.-c*c)*(-np.sin(w)*np.sin(U)+np.cos(w)*np.sqrt(1.-e**2)*np.cos(U))/(1.-e*np.cos(U))
    Vrel=V/mu
    return rho,V,Vrel
def run(task,n=6144):
    tag,m,nrep=CASES[task];obj=Model(tag,m)
    stride=obj.names.index('PB')
    rng=np.random.default_rng(6860+task);d=[];b=[];diagnostics=[]
    for i in range(nrep):
        with np.load(file(tag,m,i)) as a:
            x,w,out,ln=a['x'],a['w'],a['out'],float(a['logz'])
        ix=np.searchsorted(w.cumsum(),(np.arange(n)+rng.random(n))/n)
        assert np.max(np.abs(out[ix,7]-MJ*x[ix,stride+6]*x[ix,stride+7]))<1.e-8
        u=x[ix,stride:stride+8]
        pi=out[ix,0]+out[ix,1]*rng.normal(size=n)
        rho,V,Vrel=calc(u,pi)
        gamma=2.5*x[ix,-1]*np.log10(1./u[:,7]) if obj.islight else np.full(n,np.nan)
        errors=[];sign=[]
        v=u.copy();v[:,4:6]+=np.pi
        I=calc(v,pi)
        for j in rng.choice(n,64,replace=False):
            X,F,K,r,a=orbit(T,u[j])
            errors.append(max(abs(r-V[j]).max(),abs(K-out[ix[j],11]),abs(np.linalg.norm(X,axis=0)*a*pi[j]-rho[j]).max()))
        sign.append(max(abs(I[1]+V).max(),abs(I[0]-rho).max(),abs(I[2]+Vrel).max()))
        assert max(errors+sign)<1.e-8
        diagnostics.append(dict(tag=tag,model=m,rep=i,n=n,logz=ln,orbit_max=max(errors),flip_max=max(sign)))
        d.append((rho,V,abs(Vrel),gamma));b.append(ln)
    out=[];pairs=[];w=np.exp(np.array(b)-logsumexp(b));wt=np.repeat(w/n,n)
    rho,V,split,dm=(np.concatenate(a) for a in zip(*d))
    assert abs(sum(wt)-1.)<1.e-10
    def stat(x):
        g=x.reshape(nrep,n).mean(axis=1)
        return [w@g,g.min(),g.max()]
    for i,day in enumerate(DATES):
        z=dict(tag=tag,model=m,nrep=nrep,date=day.isoformat())
        for key,vals in [('sep',rho[:,i]),('split',split[:,i]),('mag',dm)]:
            if np.isnan(vals).all():
                for s in ('05','16','50','84','95'):z[key+s]=''
                continue
            for s,u in zip(('05','16','50','84','95'),qtile(vals,wt)):z[key+s]=u
        for threshold in (5,10,15,20):
            z['rho%d'%threshold]=stat(rho[:,i]>threshold)[0]
            z['dv%d'%threshold]=stat(split[:,i]>threshold)[0]
        for threshold in (3,5):
            z['K%dseparated'%threshold]=stat((dm<threshold)&(rho[:,i]>10.))[0] if obj.islight else ''
            z['K%dlines'%threshold]=stat((dm<threshold)&(split[:,i]>10.))[0] if obj.islight else ''
        out.append(z)
        for j in range(i+1,len(DATES)):
            if j-i>16:break
            a=abs(V[:,i]-V[:,j])
            t=dict(tag=tag,model=m,nrep=nrep,date1=day.isoformat(),date2=DATES[j].isoformat(),
                   days=T[j]-T[i],p1=stat(a>1.)[0],p3=stat(a>3.)[0],p5=stat(a>5.)[0])
            for s,u in zip(('05','16','50','84','95'),qtile(a,wt)):t['rv'+s]=u
            p=ndtri(.995)
            for name,err in [('250',.25),('500',.50),('1000',1.)]:
                r=a/(np.sqrt(2.)*err)
                for suff,u in zip(['','_min','_max'],stat(ndtr(r-p)+ndtr(-r-p))):t['power'+name+suff]=u
            pairs.append(t)
    for name,tab in [('check',diagnostics),('day',out),('pair',pairs)]:
        save(P/('future_%s_%d.csv'%(name,task)),tab)
    print(tag,m,len(out),len(pairs),max(r['orbit_max'] for r in diagnostics))
if __name__=='__main__':run(int(sys.argv[1]))
