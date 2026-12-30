"""Check historical A positions and infrared light before using either.

The predictive diagnostic for A is formed without either optical data
set or infrared flux. The updated orbit uses the joint PS1 density,
including the correlation of two different sources on each exposure.
"""
from plate_joint import *
from plate_audit import compare
from mass_light import coordinates as photometry,conditioned,stats,source,qstats,save,WIN
from paired_signal import Pair,params
from host_signal import Joint
from variable_arc import empirical
from scipy.special import ndtr
from plate_binary import Extend
import sys,zlib,os
def summarize(a,ln,z,h,o):
    f=logsumexp(ln);w=np.exp(ln-f)
    a.update(norm=f-np.log(len(ln)),support=len(ln),ess=1./(w@w),peak=w.max(),domain=w@h,ordered=w@o,both=w@(o&h))
    for k,v in z.items():
        if k in ('expected','res','sig','fK','dk')and (w@h<.99999):continue
        qstats(a,k,v,w)
    return w
def run(tag,key,form,rep,power,modes):
    n=1<<power
    seed=zlib.crc32(f'joint_{key}_{tag}_{form}_{rep}'.encode())
    rng=np.random.default_rng(seed)
    single=key!='w33'
    if single:
        g=Joint(source(form),'h'+key[1:],form,rep,seed,n,'standard',50.)
        arc=g.a;d=g.A.d
        a=params(arc,d,d['mass'],2)
        cal=ca=g.A.r0
        m=arc.plx/ca[:,4]
        ma=d['mass']*m**3;pi=ca[:,4]
        obs=g.b0+g.r0;ref=obs;err=g.error
        def fit(mode):
            k=Single(key,a,g.B,mode)
            l=k.solve(ca,test=True,details=True)+g.r0
            lo=k.m.value(pi)+g.r0
            return k,k.p,k.q,l,lo
    else:
        arc=empirical('a1','leave',1.)[0]
        g=Pair(rep,n,primary=arc,src='vrState')
        d=g.da
        A=Marginal(arc,d,g.x);B=Marginal(g.b,g.db,g.y)
        ca=A.cal;cb=B.cal;cal=d['cal']
        va=A.var+.15**2;vb=B.var+.15**2
        pi=(vb*A.plx+va*B.plx)/(va+vb)
        ma=d['mass']*(arc.plx/pi)**3
        mb=g.db['mass']*(g.b.plx/pi)**3
        a=params(arc,d,ma,1);b=params(g.b,g.db,mb,1)
        obs=g.sky(.15)[1]
        ref=agree(A.plx,A.var,B.plx,B.var)
        err=max(A.err,B.err,g.err)
        def fit(mode):
            k=Double(a,b,A,B,mode)
            l=k.solve(ca,cb,test=True,details=True)
            u=Extend(b,B,k.p[1])
            # Use the independent infrared light response in the
            # B-only comparison as in the two-source likelihood.
            if getattr(k.p[1],'infrared',False):
                u.col.root=k.b.root;u.w=k.b.G
                u.response=k.b.change
            s,t,v=u.run(cb,test=True)
            lo=s+agree(A.plx,A.var,t,v)
            k.err=max(k.err,u.err)
            return k,*k.p,l,lo
    z,h,o=photometry(key,ma,d['frac'],pi,arc.L)
    extra=dict(period=d['h'][:,0],ecc=d['h'][:,1],jitter=d['j'],muE=ca[:,2],muN=ca[:,3])
    if not single:extra.update(mB=mb,fracB=g.db['frac'],pB=g.db['h'][:,0])
    z.update(extra)
    w0=np.exp(obs-logsumexp(obs))
    label=dict(tag=tag,key=key,form=form,rep=rep,samples=n,seed=seed,input_test=err,light=arc.L)
    rows=[];orbits=[];detail=[];colors=[]
    out=dict(**label,mode='Gaia')
    summarize(out,ref,z,h,o);orbits.append(out)
    for mode in modes:
        k,p,q,l,lo=fit(mode)
        f=k.a
        tr=f.width
        mm=cal[:,:5]@f.x.T+(f.f-f.F)[:,None]*f.r
        U=rng.standard_normal((n,f.ncol))@f.root.T
        mm+=f.r*(U@f.g.T+f.change)
        prob=ndtr(-f.f/tr)+ndtr((f.f-1.)/tr)if tr else 0.
        inf,sky=compare(p,mm,w0,seed+121)
        lab=dict(**label,mode=mode)
        if mode in ('paired','long'):
            detail.extend(dict(**lab,**d)for d in sky)
            b0=dict(**label,mode='PS1B' if mode=='paired' else 'longB')
            summarize(b0,lo,z,h,o);orbits.append(b0)
        info=dict(**lab,**p.meta,**inf,scale=p.scale,check=k.err,light_prior=tr,leak=prob)
        for name,t in [('base',ref),('old',lo),('joint',l)]:
            r=logsumexp(t);w=np.exp(t-r)
            info[name]=r-np.log(n)
            info[name+'_ess']=1./(w@w)
            info[name+'_peak']=w.max()
        info['additional']=info['joint']-info['old']
        info['TV']=.5*np.sum(abs(w-np.exp(lo-logsumexp(lo))))
        part=lambda x:logsumexp(x[:n//2])-logsumexp(x[n//2:])
        info['halves']=abs(part(l)-part(lo))
        rows.append(info)
        print(key,form,mode,'tail',inf['tail'],'mass',w@ma,'density',info['additional'],'ESS',info['joint_ess'],'test',k.err,flush=True)
        for col,source0,pl in [('A',k.color,p)]+([] if single else [('B',k.colorB,q)]):
            for j,band in enumerate(pl.band):
                v=source0[:,j]
                colors.append(dict(**lab,side=col,band=band,f=w@v,below=w@(v<0.),above=w@(v>1.)))
        v=dict(**lab)
        summarize(v,l,z,h,o);orbits.append(v)
        if mode in ('paired','long'):
            for name,sig,order in [('K',.10,False),('stars',.10,True),('wideK',.30,True)]:
                lp=conditioned(z,h,o,sig,order)
                if not np.isfinite(lp).any():continue
                v=dict(**label,mode=name if mode=='paired'else 'long_'+name)
                summarize(v,l+lp,z,h,o);orbits.append(v)
    root=WIN/tag;root.mkdir(exist_ok=True)
    for kind,group in [('predict',rows),('orbit',orbits),('colors',colors),('exposure',detail)]:
        if group:save(root/f'{kind}_{key}_{form}_{rep}.csv',group,list(dict.fromkeys(k for a in group for k in a)))
if __name__=='__main__':
    tag,cases,level,modes=sys.argv[1:5]
    rep,k=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cases.split(',')))
    key,form=cases.split(',')[k].split('_')
    run(tag,key,form,rep,int(level),modes.split(','))
