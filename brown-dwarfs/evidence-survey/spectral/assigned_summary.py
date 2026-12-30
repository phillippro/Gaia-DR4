"""Exchange diagnostics for physical and partially switched CD hypotheses.

Condition on the same 22 profile measurements, two directly measured Gaia
tracks, relative positions and primary velocities. The AA and BB endpoints
are physical, the intermediate sky/RV assignments are controls. Every law
has equal prior probability. Replicates estimate numerical sensitivity.
"""
from assigned import *
from secondary_summary import entry,STORE,write,lm,quantile,logsumexp
from scipy.special import expit
from scipy.stats import qmc
from scipy.optimize import brentq
from pathlib import Path
import hashlib
samples='AA BB AB BA A0 B0 00'.split()
channels=[('AA','BB'),('A0','B0'),('AB','BB'),('AA','BA'),('A0','AB'),('B0','BB'),
    ('AA','A0'),('BA','B0'),('00','BB'),('00','AA'),('00','A0'),('00','B0')]
keys='joint_target fixed_target joint_allfraction fixed_allfraction'.split()
def calc(base,k,law,r):
    tag,scope=base.split('_')
    opt=base+'_'+k
    if k=='00':opt=tag
    if k=='BB' and base=='joint_target':opt=base
    if k=='BB' and scope=='allfraction':opt=tag+'F'
    return entry(opt,law,0 if k=='00' else 2,r)
def hmodel(base,k,law):
    return mb.Shape(base.split('_')[0],law,0) if k=='00' else Swap(base+'_'+k,law)
def load(base,k,law,r):
    key,l,ess,seed,err=calc(base,k,law,r)
    model=hmodel(base,k,law)
    with np.load(STORE/(key+'.npz'),allow_pickle=False) as z:
        assert int(z['seed'])==seed and abs(float(z['logz'])-l)<1.e-7 and list(z['fields'])==model.labels
        w=z['w'];sel=w>1.e-14;w=w[sel]
        assert abs(w.sum()-1.)<1.e-7 and np.all(w>=0.)
        x=z['x'][sel];ll=z['ll'][sel]
        y=z['y'][sel]
    w/=w.sum()
    q=np.arange(len(x)) if len(x)<500 else np.argsort(w)[-50:]
    e=np.max(np.abs(np.array([model.ll(p) for p in x[q]])-ll[q]))
    assert e<1.e-6,(base,k,law,r,e)
    clip=np.ones(len(x))
    if k!='00':
        z={s:y[:,model.labels.index(s)] for s in ('Pb','eb','Kb','ms','frac','mb','mtot','ciB','alphaB','Ja','Jb','slopeOdd','slopeEven')}
        m=z['mtot']*MJ-z['mb']
        unit=np.cbrt(z['mb']*m*m)
        z['massA']=unit*z['frac']
        low,high,_=regions[base.split('_')[1]]
        lim=np.minimum(13./unit,high)
        # Same prior on both sides, conditional on masses. Divide by
        # the surviving probability, not the retained posterior mass.
        assert np.min(lim)>low
        assert np.min(z['frac'])>=low and np.max(z['frac'])<high
        clip=np.where(z['massA']<=13.,np.log(high/low)/np.log(lim/low),0.)
        assert (w@clip)>0.
    else:z={}
    return dict(key=key,lnZ=l,err=err,ess=ess,model=model,x=x,w=w,ll=ll,check=e,col=z,
        logcap=np.log(w@clip),clip=clip)
def reevaluate(h,X):
    return np.fromiter((h.ll(x) for x in X),dtype=float,count=len(X))
def nullvector(o,t,rep):
    s=int(hashlib.sha256((o['key']+t['key']+str(rep)).encode()).hexdigest()[:8],16)
    n=len(o['x'])
    u=qmc.Sobol(7,seed=s,scramble=True).random_base2(int(np.ceil(np.log2(n))))[:n]
    return np.ascontiguousarray(np.c_[o['x'][:,:11],u,o['x'][:,11:]])
def switch(i,j,a,b,rep):
    # In both cases the common base measure is that on the transformed
    # unit hypercube, including the normal draws. The period proposal
    # Jacobian is part of each fitted likelihood. Augment the null using
    # the same uniform proposal in the seven missing orbit coordinates.
    x=a['x'] if i!='00' else nullvector(a,b,rep)
    y=b['x'] if i!='00' else np.ascontiguousarray(np.delete(b['x'],np.s_[11:18],axis=1))
    assert x.shape[1]==b['model'].dim and y.shape[1]==a['model'].dim
    A=reevaluate(b['model'],x)-a['ll']
    B=b['ll']-reevaluate(a['model'],y)
    assert not np.isnan(A).any() and not np.isnan(B).any()
    def left(r):return a['w']*expit(A-r)
    def right(r):return b['w']*expit(r-B)
    diff=b['lnZ']-a['lnZ']
    val=dict(left=i,right=j,draw=rep,nested=diff,capshift=b['logcap']-a['logcap'],err=np.hypot(a['err'],b['err']))
    if not np.isfinite(A).any() or not np.isfinite(B).any():return dict(**val,flag=1,overlap=0.)
    f=lambda r:left(r).sum()-right(r).sum()
    if f(-600.)<=0. or f(600.)>=0.:return dict(**val,flag=1,overlap=0.)
    u=brentq(f,-600.,600.,xtol=2.e-10)
    h,v=left(u),right(u);prob=h.sum()
    if prob<1.e-40:return dict(**val,flag=1,overlap=2.*prob)
    assert abs(prob-v.sum())<1.e-9
    h/=prob;v/=v.sum()
    eff=min(1./(h@h),1./(v@v));worst=max(h.max(),v.max())
    val.update(bar=u,comparison=u-diff,overlap=2.*prob,ess=eff,largest=worst,
        flag=int(eff<60 or worst>.06 or 2.*prob<.015 or abs(u-diff)>1.))
    return val
def detail(base,law,r,check=False):
    if check:use=['AA','BB','00']
    else:use=samples
    d={k:load(base,k,law,r) for k in use}
    a=[]
    for i,j in channels:
        if i not in d or j not in d:continue
        for z in range(2 if i=='00' and not check else 1):
            row=switch(i,j,d[i],d[j],z)
            print(base,law,r,i,j,z,round(row['nested'],3),round(row.get('bar',np.nan),4),
                round(row['overlap'],4),row['flag'],flush=True)
            a.append(dict(case=base,law=law,rep=r,**row))
    t=[]
    for k,u in d.items():
        for cap in [0,1]:
            w=u['w']*(1. if cap==0 else u['clip'])
            rev=0. if cap==0 else u['logcap']
            w/=w.sum()
            v=dict(case=base,law=law,rep=r,assignment=k,cap=cap,logZ=u['lnZ']+rev,err=u['err'],correction=rev,
                ess=1./(w@w),maxw=w.max(),check=u['check'])
            for m,y in u['col'].items():
                for q,p in zip(['05','16','50','84','95'],quantile(y,w)):v[m+q]=p
            t.append(v)
    dest=('test_assign/' if check else 'assign/')+base+'_'+law+'_'+str(r)
    (H/dest).parent.mkdir(exist_ok=True)
    write(dest+'_edges',a);write(dest+'_terms',t)
def pooled(base,n):
    for k in ['AA','BB']:
        comp={}
        for law in laws:
            for r in range(n):
                d=load(base,k,law,r)
                comp[law,r]={i:d[i] for i in ['w','lnZ','logcap','clip','col']}
        rows=[]
        for cap in [0,1]:
            z=np.array([h['lnZ']+(h['logcap'] if cap else 0.) for h in comp.values()])
            v=np.exp(z-logsumexp(z))
            s=[]
            for c,h in zip(v,comp.values()):
                w=h['w']*(h['clip'] if cap else 1.)
                s.append(c*w/w.sum())
            w=np.concatenate(s);assert abs(w.sum()-1.)<1.e-8
            row=dict(case=base,assignment=k,cap=cap,logZ=lm(z),ess=1./(w@w),largest=max(w))
            for law in laws:row['w_'+law]=sum(v[i] for i,(j,r) in enumerate(comp) if j==law)
            vals={m:np.concatenate([d['col'][m] for d in comp.values()]) for m in h['col']}
            row.update(m13=w@(vals['massA']>13.),near=w@((vals['Pb']>=150.)&(vals['Pb']<=200.)))
            for m,y in vals.items():
                for t,v0 in zip(['05','16','50','84','95'],quantile(y,w)):row[m+t]=v0
            rows.append(row)
        write('assign/'+base+'_'+k+'_pool',rows)
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='check':
        for t in ['joint_target','joint_allfraction','fixed_target','fixed_allfraction']:detail(t,'broad',0,True)
    elif cmd=='pool':pooled(sys.argv[2],int(sys.argv[3]))
    else:
        i,r=divmod(int(cmd),7);detail(sys.argv[2],laws[r],i)
