"""Weighted two-sided normalization ratios in the same physical coordinates.

At either end draw only missing orbits from the envelope measure. A direct
a <-> b switch holds the relative perturbation fixed (node + pi). For
the two-moon fit also approach independently from each single host.
"""
from infer import *
from scipy.special import expit
from scipy.optimize import brentq
routes=[(0,1),(0,2),(1,3),(2,3),(1,2)]
def bridge(d,h):
    # d = log unnormalized higher endpoint minus lower at each draw.
    def parts(x):return h[0]*expit(d[0]-x),h[1]*expit(x-d[1])
    def fun(x):
        a,b=parts(x)
        return a.sum()-b.sum()
    x=brentq(fun,-1.e4,1.e4,xtol=1.e-10)
    a,b=parts(x);z=a.sum()
    assert abs(z-b.sum())<1.e-8
    def ess(u):return float(u.sum()**2/(u@u)) if u.max()>0. else 0.
    return dict(ell=x,overlap=2*z,eff0=ess(a),eff1=ess(b),max0=a.max()/z,max1=b.max()/z)
def readfit(key,rep,j):
    r,=read(f'fits/{key}_{rep}_{j}')
    with np.load(pos(key,rep,j)) as v:
        assert abs(float(v['lnZ'])-float(r['lnZ']))<1.e-7
        return r,{k:v[k] for k in ['p','meta','w','ll','observations','proposal']}
def extra(h,p,i,seed0):
    z=qmc.Sobol(7,scramble=True,seed=seed0).random_base2(int(np.ceil(np.log2(len(p)))))[:len(p)]
    l,u=h.range
    t=13+7*i
    p[:,t]=l*(u/l)**z[:,0];p[:,t+1]=.6*z[:,1]
    p[:,t+2]=z[:,2];p[:,t+3]=a0*(a1/a0)**z[:,3]
    p[:,t+4]=2.*z[:,4]-1.
    p[:,t+5:t+7]=T*z[:,5:]
def mask(x,m,j,label):
    good=np.ones(len(x),bool)
    for z in range(2):
        if j&(1<<z):
            if label=='physical':good&=(m[:,8+z]>=.001)&(m[:,8+z]<1./11.)
            else:good&=(x[:,16+7*z]>=.001)&(x[:,16+7*z]<.08)
    return good
def source(h,key,rep,i,r):
    a,d=readfit(key,rep,i)
    assert d['observations']==digest(h.d)
    np.testing.assert_allclose(h.args,d['proposal'],rtol=1.e-6,atol=1.e-7)
    return a,d
def do_bridge(h,key,rep,pair,start,end,s=0):
    i,j=pair
    row=dict(case=key,rep=rep,left=i,right=j,repdraw=s,change=str(i)+str(j))
    d=[];w=[];diff=[];base=[]
    for k,z,(a,b) in ((i,j,start),(j,i,end)):
        p=b['p'].copy()
        if i==1 and j==2:p=match(p,k)
        elif k==i:
            ii=0 if i^j==1 else 1
            extra(h,p,ii,seed(f'{key}_{k}_{z}_{rep}_{s}'))
        y,u=h.many(p,z)
        same,t=h.many(p,k)
        e=max(abs(same-b['ll']))
        assert e<2.e-5,(k,e)
        diff.append(e)
        d.append(np.clip((y-b['ll'])*(1. if k==i else -1.),-1.e40,1.e40))
        w.append(b['w'])
        base.append(a)
    r=bridge(d,w)
    row.update(r,consistency=max(diff))
    nested=float(base[1]['lnZ'])-float(base[0]['lnZ'])
    row.update(nested=nested,comparison=r['ell']-nested)
    for law in ['physical','common']:
        v=[float(t[law+'_corr']) for t in base]
        row['log_'+law]=r['ell']+v[1]-v[0]
        row['nested_'+law]=nested+v[1]-v[0]
    return row
def intervals(h,key,rep,j,payload):
    if j==0:return []
    r,b=payload;good=mask(b['p'],b['meta'],j,'physical')
    w=b['w']*good;w/=w.sum()
    t,l=h.range
    e=[d for d in (1.,3.,10.,20.,40.,60.,90.,130.,180.,300.) if t<=d<=l]
    assert min(e)==t and max(e)==l
    out=[]
    for a in range(2):
        if not j&(1<<a):continue
        p=b['p'][:,13+7*a];m=b['meta'][:,6+a];f=b['meta'][:,8+a]
        bp=e+[t];z=[.001,.003,.007,.015,.03,.05,1./11.]
        for c in list(zip(e,e[1:]))+[(t,l)]+([(max(60.,t),min(130.,l))] if t==10. and l>=180. else []):
            for q0,q1 in list(zip(z,z[1:]))+[(z[0],z[-1]),(.015,z[-1]),(.03,z[-1])]:
                left,right=c
                near=(p>=left)&(p<right)&(f>=q0)&(f<q1)
                v=w[near];area=np.log(right/left)/np.log(l/t)*np.log(q1/q0)/np.log(z[-1]/z[0])
                row=dict(case=key,rep=rep,model=j,side=['Ba','Bb'][a],lo=left,hi=right,f0=q0,f1=q1,
                    prior=area,post=v.sum(),factor=v.sum()/area,ess=0.,maximum=1.)
                if len(v) and v.sum()>0.:
                    u=v/v.sum()
                    row.update(ess=1./(u@u),maximum=u.max())
                    if row['ess']>=25:
                        for tag,d in zip(['05','16','50','84','95'],quant(m[near],u)):row['m'+tag]=d
                out.append(row)
    return out
def run(key,rep):
    h=Setup(key);z=[source(h,key,rep,j,None) for j in range(4)]
    rows=[]
    for pair in routes:
        changes=[do_bridge(h,key,rep,pair,z[pair[0]],z[pair[1]],s)
                for s in range(1 if pair==(1,2) else 3)]
        rows.extend(changes)
        x=changes[0]
        print(key,rep,pair,round(x['log_physical'],4),x['overlap'],flush=True)
    save(f'ratios/{key}_{rep}',rows)
    save(f'regions/{key}_{rep}',[q for j,d in enumerate(z) for q in intervals(h,key,rep,j,d)])
if __name__=='__main__':
    tags=sys.argv[2].split(',')
    r,i=divmod(int(sys.argv[1]),len(tags))
    run(tags[i],r)
