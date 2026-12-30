"""Condition on the same 22 calibrated observing nights for every orbit family.

Combine in evidence space. Each law and both A cases receive the same prior
mass independently of how many numerical repeats were run. Repetitions
are paired for a numerical check only. Conditional on this entire setup,
draw full correlated samples for a separate dynamical stress test.
"""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from profile_summary import H,STORE,write,names,quantile
observables='Pb eb Kb ms ciB mb alphaB Jb frac Pin Kin minner fin alphaInner g0 g1 gx gy phiB nodeB plx slopeOdd slopeEven'.split()
parts=['C','E','CC','EC','F']
def lm(a):
    return logsumexp(a)-np.log(len(a))
def base(tag,law,j,r):
    if tag=='vel':
        p=H.parent/('skyfit_rawsegSpline_%s_grouped_%d_%d_0.csv'%(law,j,r))
        a,=csv.DictReader(p.open())
        assert a['mode']=='grouped' and a['law']==law
        return float(a['logz'])
    return entry(tag,law,j,r)[1]
def entry(opt,law,j,r):
    key=f'{opt}_{law}_{j}_{r}'
    row,=csv.DictReader((H/('orbit_'+key+'.csv')).open())
    assert (row['case'],row['law'],int(row['j']),int(row['rep']),int(row.get('nights',22)))==(opt,law,j,r,22)
    assert float(row['check'])<1.e-5
    return key,float(row['logZ']),float(row['ess']),int(row['seed']),float(row['error'])
def load(vals):
    key,l,_,seed,_=vals
    with np.load(STORE/(key+'.npz'),allow_pickle=False) as z:
        assert int(z['seed'])==seed and abs(float(z['logz'])-l)<1.e-7
        f=list(z['fields'])
        w=z['w']
        assert abs(w.sum()-1.)<1.e-8 and np.all(w>=0)
        use=w>1.e-12
        assert w[~use].sum()<1.e-6
        Y=z['y'][np.ix_(use,[f.index(k) for k in observables])]
        assert np.isfinite(Y).all()
        return Y,w[use]/w[use].sum()
def summary(opt,n):
    extra=next(m for m in parts if opt.endswith(m) and opt[:-len(m)] in ['vel','joint','fixed'])
    tag=opt[:-len(extra)]
    ref=4 if tag=='vel' else 3
    odds=[];post=[];fits={}
    for key in np.ndindex(len(names),2,n):
        i,j,r=key
        fits[key]=entry(opt,names[i],j+2,r)
    cache={k:load(v) for k,v in fits.items()}
    for law in names+['mix']:
        indices=[names.index(law)] if law!='mix' else list(range(len(names)))
        for rep in list(range(n))+['mix']:
            R=range(n) if rep=='mix' else [rep]
            B=range(ref) if rep=='mix' else [rep%ref]
            use=[(i,j,r) for i in indices for j in range(2) for r in R]
            a=np.array([lm([base(tag,names[i],j,r) for i in indices for r in B]) for j in range(4)])
            s=np.array([lm([fits[i,j,r][1] for i in indices for r in R]) for j in range(2)])
            meta=dict(case=opt,shape=tag,model=extra,law=law,rep=rep)
            t=dict(**meta,reference_rep=ref if rep=='mix' else rep%ref,live_reps=len(R),count=len(use),
                min_ess=min(fits[k][2] for k in use),max_error=max(fits[k][4] for k in use),
                ln_null=lm(a[:2]),ln_sat=lm(s),
                lnZ_0=a[0],lnZ_A=a[1],lnZ_B=s[0],lnZ_AB=s[1])
            for lab,bf in [('A0',a[1]-a[0]),('B0',s[0]-a[0]),('ABA',s[1]-a[1]),('ABB',s[1]-s[0]),
                    ('mixed',lm(s)-lm(a[:2])),('default',lm(a[2:])-lm(a[:2])),('relative',lm(s)-lm(a[2:]))]:
                t['ln_'+lab]=bf;t[lab]=np.exp(bf)
            odds.append(t)
            if law!='mix' and rep!='mix':continue
            z=np.array([fits[k][1] for k in use])
            Z=np.exp(z-logsumexp(z))
            y=np.vstack([cache[k][0] for k in use])
            w=np.concatenate([s*cache[k][1] for k,s in zip(use,Z)])
            assert abs(w.sum()-1.)<1.e-7
            arr=dict(zip(observables,y.T))
            q=arr['fin']+arr['frac'];M=arr['mb']
            assert np.allclose(arr['ms']+arr['minner'],q*M) and q.max()<1./11.+1.e-8
            arr['qtotal']=q/(1.-q);arr['mstotal']=M*q
            u=dict(**meta,n=len(w),ess=1./(w@w),max_w=w.max(),
               peak170=w@((arr['Pb']>150.)&(arr['Pb']<200.)),alias=w@((arr['Pb']>104.)&(arr['Pb']<123.)),
               near170=w@(abs(arr['Pb']-169.45)<5.),gt05=w@(arr['ms']>.5),gt1=w@(arr['ms']>1.))
            for i in indices:u['weight_'+names[i]]=sum(s for k,s in zip(use,Z) if k[0]==i)
            if len(extra)==2:
                # Exact Jacobi reflex masses for a hierarchy with total mass M.
                # alpha_outer/a_o = m_o/M, alpha_inner/a_i = m_i/(M-m_o).
                # The kinematic fit used M in BOTH semimajor axes.
                mi=arr['minner']*(1.-arr['frac'])**(2./3.)
                host=M-mi-arr['ms']
                p=arr['Pb']/arr['Pin']
                a=np.cbrt(1.-arr['frac'])/p**(2./3.)
                d=2.*(1.-a)/(1.+a)*np.cbrt(3.*host/(mi+arr['ms']))
                arr.update(jacobi_minner=mi,Pratio=p,spacing=d)
                u.update(ratio2=w@(abs(p/2.-1.)<.05),short87=w@(abs(arr['Pin']-87.46)<5.),
                         pair=w@((abs(arr['Pin']-87.46)<5.)&(abs(arr['Pb']-169.45)<5.)),
                         inner100=w@(arr['Kin']>100.),passing=w@(d>np.sqrt(12.)),
                         crossing=w@(1.-arr['eb']<a))
                if law=='mix':
                    # Randomization before systematic sampling removes order correlations.
                    rng=np.random.default_rng(603871+765*parts.index(extra)+83*['vel','joint','fixed'].index(tag)+(99 if rep=='mix' else rep))
                    seq=rng.permutation(len(w))
                    count=8192
                    g=seq[np.searchsorted(w[seq].cumsum(),(np.arange(count)+rng.random())/count)]
                    rng.shuffle(g)
                    np.savez_compressed(STORE/f'draws_{opt}_{rep}.npz',
                        **{k:v[g] for k,v in arr.items()},row=g,rep=rep,case=opt)
            for k,v in arr.items():
                if k in ['gx','gy','g0','g1','phiB','nodeB','plx']:continue
                for t0,t1 in zip(['05','16','50','84','95'],quantile(v,w)):u[k+t0]=t1
            post.append(u)
    print(opt,*(round(odds[-1][k],5) for k in ['mixed','default','relative']),post[-1].get('pair'),flush=True)
    return odds,post
if __name__=='__main__':
    opts,n,label=sys.argv[1:]
    a=[];b=[]
    for opt in opts.split(','):
        x,y=summary(opt,int(n));a.extend(x);b.extend(y)
    write('additional_'+label,a)
    write('additional_post_'+label,b)

