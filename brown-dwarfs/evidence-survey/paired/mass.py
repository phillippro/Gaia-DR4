"""Evidence by companion mass fraction, conditional on A or averaged over A.
Uses the same Bennett root and support checks as the Luhman and map fits.
"""
from extended import *
from scipy.stats import qmc
import sys
sys.path.insert(1,str(P.parent/'scripts'))
from region_bridge import one,validate
ROOT=P/'regions'
def run(c,r,expo):
    out=[];checks=[]
    for j in (0,1):
        k=j+2;key=search.seed(c,j,r,761019)
        rng=np.random.default_rng(key)
        U=qmc.Sobol(7,scramble=True,seed=key+1).random_base2(expo)
        a,b=Extended(c,j),Extended(c,k)
        with np.load(search.root(c,j,r)) as small:
            ix=rng.choice(len(small['w']),len(U),p=small['w'])
            zz=np.c_[small['U'][ix],U];ll=small['ll'][ix]
            np.testing.assert_allclose(search.logvalues(a,zz[:30,:-7]),ll[:30],rtol=0.,atol=1.e-7)
            z=float(small['logz'])
        v=np.full(len(ix),-np.inf);P0=np.zeros(len(ix));q0=P0.copy()
        for i,u in enumerate(zz):
            y=b(u)
            if y<=-1.e80:continue
            v[i]=y-ll[i];q0[i]=b.o[51];P0[i]=b.u[21]
        sel=np.isfinite(v)
        np.testing.assert_allclose(P0[sel],10.*30.**U[sel,0],rtol=1.e-11)
        assert min(q0[sel])>=.001-1.e-10 and max(q0[sel])<=.1+1.e-10
        with np.load(search.root(c,k,r)) as large:
            mask=large['w']>1.e-15
            x=large['U'][mask];p=large['p'][mask];d=large['meta'][mask];w=large['w'][mask];w/=w.sum()
            l=large['ll'][mask]
            np.testing.assert_allclose(search.logvalues(b,x[:30]),l[:30],rtol=0.,atol=1.e-6)
            delta=l-search.logvalues(a,x[:,:-7])
            mass=d[:,7];q=d[:,51];period=p[:,21];amp=p[:,24]*(1. if a.close else d[:,36])
            np.testing.assert_allclose(q,amp/d[:,36]/((d[:,5]/J)*(period/Y)**2)**(1./3),rtol=1.e-10)
            assert min(q)>=.001-1.e-10 and max(q)<=.1+1.e-10
            info=dict(case=c,key=a.key,rep=r,seed=key,j=j,label=('B0' if j==0 else 'AB_A'),n=len(U),nested=float(large['logz'])-z)
        cells=[]
        def region(tag,low,high,ql,qh):
            use=(period>=low)&(period<high)&(q>=ql)&(q<qh)
            cut=(P0>=low)&(P0<high)&(q0>=ql)&(q0<qh)
            pr=math.log(high/low)/math.log(30.)*math.log(qh/ql)/math.log(100.)
            y=one(pr,v,ix,delta,w,cut,use)
            row=dict(**info,section=tag,p0=low,p1=high,q0=ql,q1=qh,prior=pr,**y)
            if use.any():
                for s,x in [('m',mass),('q',q),('per',period),('alpha',amp)]:
                    for t,y1 in zip(['05','16','50','84','95'],search.quantile(x[use],w[use]/w[use].sum())):row[s+t]=y1
            if 'lnBF' in row and tag!='full':row['gap']=abs(row['lnBF']-base['lnBF']-np.log(row['post']/pr))
            if 'lnBF' in row:row.update(forward=np.exp(logsumexp(v[cut])-np.log(len(v)*pr)))
            out.append(row);return row
        base=region('full',10.,300.,.001,.10)
        assert abs(base['post']-1.)<1.e-8
        for lo in [.003,.005,.01,.02,.03,.05]:region('above',10.,300.,lo,.10)
        for lo,hi in [(10.,30.),(30.,100.),(100.,300.)]:
            region('period',lo,hi,.001,.10)
            for u,t in [(.001,.01),(.01,.03),(.03,.10)]:cells.append(region('grid',lo,hi,u,t))
        assert abs(sum(b['prior'] for b in cells)-1.)<1.e-8 and abs(sum(b['post'] for b in cells)-1.)<1.e-7
        lz=logsumexp([s['ln_joint'] for s in cells if 'ln_joint' in s])
        checks.append(dict(**info,lnBF=base['lnBF'],overlap=base['overlap'],gap=lz-base['lnBF'],
            nmiss=sum('ln_joint' not in s for s in cells),forward=base.get('forward',''),missing=sum(s['post'] for s in cells if 'ln_joint' not in s)))
        print(checks[-1],flush=True)
    ROOT.mkdir(exist_ok=True)
    write(ROOT/('cells_%s_%d.csv'%(c,r)),out);write(ROOT/('valid_%s_%d.csv'%(c,r)),checks)
if __name__=='__main__':
    validate();i=int(sys.argv[1]);keys=list(SYSTEMS) if sys.argv[2]=='all' else sys.argv[2].split(',')
    run(keys[i%len(keys)],i//len(keys),int(sys.argv[3]))

