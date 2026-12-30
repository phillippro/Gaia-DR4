"""Reassess the host comparison with earlier absolute optical positions.

The starting point is one draw from the fitted image binary. The same
draws enter the Gaia-only and extended branches, before normalization.
One likelihood for a given datum. The optical positions are evaluated
at the proposed orbit and parallax for each hypothesis.
"""
import sys,os,zlib
from itertools import product
from collections import defaultdict
import numpy as np
from scipy.special import logsumexp
from scipy.stats import qmc
from plate_likelihood import PlateCompanion,plate
from host_signal import Joint,WIN,save
from host_guided import prepare,Map
def combine(data):
    return {k:np.concatenate(v)for k,v in data.items()}
def add(d,x):
    for k,v in x.items():d[k].append(v)
def aggregate(tag,details,variables,hypotheses):
    x=combine(variables)
    ok=x['pass5']
    n=len(ok)
    assert n==details['N']*details['repeat']
    # Use identical prior mass for all compared models. 'null' here
    # includes both outer systems, their noise terms and all offsets.
    w=x['adjust']
    out=[];bins=[];paired=[];empty=[]
    for cut in (5.,8.):
        keep=ok&(x['guard']>=cut)
        if not keep.any():
            f=x['planet']/x['m']
            empty.append(dict(**details,guard=cut,used=0,tested=n,smallest=float(min(x['planet'])),
                    minimum_multiplier=float(min(f)),maximum_multiplier=float(max(f)),
                    allowed_mass=int(sum((x['planet']>=1.)&(x['planet']<=13.)))))
            continue
        total=logsumexp(w[keep]);order=np.flatnonzero(keep)
        lab=dict(**details,guard=cut,used=int(keep.sum()),mass=np.exp(total),
                 coverage=np.exp(total)/n,norm=np.mean(np.exp(w)))
        base={}
        for method,m in hypotheses.items():
            ll=combine(m)
            if details['matched']:ll.pop('both',None)
            y=dict(**lab,method=method)
            for k,q in ll.items():
                a=q+w
                assert np.isfinite(a[keep]).all(),(method,k)
                z=a[keep];t=logsumexp(z)
                u=np.exp(z-t)
                low=order<n//2
                better=np.argmax(z)
                y.update({k:t-total,k+'_ess':1./(u@u),k+'_peak':max(u),
                          k+'_half':logsumexp(z[low])-logsumexp(z[~low])})
                for var in ('m','period','planet','pA'):
                    val=x[var][keep]
                    y[k+'_'+var]=u@val
                    y[k+'_winner_'+var]=val[better]
                if method=='Gaia':
                    base[k]=z
                else:
                    ref=base[k]
                    g=ref-logsumexp(ref);diff=z-ref
                    v=np.exp(g)
                    center=v@diff;score=t-logsumexp(ref)
                    paired.append(dict(**lab,method=method,model=k,gain=score,
                            expected=center,sd=np.sqrt(v@(diff-center)**2),
                            TV=.5*sum(abs(u-v)),posterior_KL=u@diff-score,prior_KL=score-center))
            out.append(y)
            if cut!=5.:continue
            # Keep regional integrals unnormalized. Each bin contributes
            # its own null before the filter for the satellite is applied.
            for left,right in ((.5,10.),(10.,40.),(40.,100.),(100.,300.)):
                for lo,hi in ((0.,1.),(1.,5.),(5.,9.),(9.,13.000001)):
                    sel=keep&(x['m']>=lo)&(x['m']<hi)&(x['period']>=left)&(x['period']<right)
                    if not sel.any():continue
                    b=dict(**lab,method=method,left=left,right=right,lo=lo,hi=hi,
                         support=sum(sel),fraction=np.exp(logsumexp(w[sel])-total))
                    for k,q in ll.items():
                        part=(q+w)[sel]
                        t=logsumexp(part)
                        b[k]=t-total
                        b[k+'_ess']=np.exp(2.*t-logsumexp(2.*part))
                    bins.append(b)
    path=WIN/tag;path.mkdir(exist_ok=True)
    stem='_'.join(str(details[k])for k in ('key','kind','vis','law','matched','component','primary','rep'))+'.csv'
    for seq,m in [('main',out),('region',bins),('update',paired),('empty',empty)]:
        if not m:continue
        save(path/(seq+'_'+stem),m,list(dict.fromkeys(k for r in m for k in r)))
    return out
def assess(tag,key,kind,vis,law,match,primary,rep,power,repeat,modes):
    n=1<<power;code='h'+key[1:]
    seed=zlib.crc32(f'opt_{key}_{tag}_{rep}_{kind}_{vis}_{law}_{match}_{primary}'.encode())
    code='h'+key[1:];guided=key=='w23'and primary==1
    if guided:
        g,lab=prepare(tag,code,'common','rMass',rep,power,repeat,kind,vis,law,match)
        model=Map(vis,kind,.4)
    else:
        g=Joint('rMass',code,'common',rep,seed,n,'standard',50.)
        assert not g.rv.n or (primary==2 and kind=='pub')
    details=dict(tag=tag,key=key,kind=kind,vis=vis,law=law,matched=int(match),component=0,primary=primary,
        rep=rep,seed=seed,N=n,repeat=1<<repeat,guided=int(guided),nrv=g.rv.n)
    sky=g.A.r0[:,4]
    models={m:PlateCompanion(g.B,plate(key,m)) for m in modes}
    base={name:b.value(sky)for name,b in models.items()}
    U=qmc.Sobol(15,seed=seed).random_base2(power+repeat).reshape(-1,n,15)
    variables=defaultdict(list);run={k:defaultdict(list)for k in ['Gaia']+modes}
    err=0.
    for j,t in enumerate(U):
        g.rng.shuffle(t)
        if guided:u,adj,_=model.sample(g,t,law,match)
        else:u=t[:,:14];adj=np.zeros(n)
        q,v,r0,r,ok,guard=g.solve(u,law,primary,match)
        add(variables,dict(m=q['m'],period=q['period'],planet=q['planet'],pA=q['pA'],guard=guard,pass5=ok,adjust=adj))
        if j==0 and guided:
            ii=np.flatnonzero(ok)[:3]
            for s in (1,-1):g.rv.test(g.long[ii]+s*g.last_curve[ii])
        for name,s in run.items():
            if name=='Gaia':l=v
            else:
                b=models[name]
                sp=b.project(g.last_par);gain=q['common'];pa=g.last_pa
                l=dict(null=base[name],A=b.value(pa)+gain,B=b.value(sky,sp))
                if not match:l['both']=b.value(pa,sp)+gain
                if j==0:
                    err=max(err,b.test(pa[:12],tuple(a[:12]for a in sp)))
                    if match:
                        err=max(err,max(abs(v['A'][:12]-gain[:12]-g.B.value(pa[:12]))))
            add(s,{k:x+(r0 if k in ('null','B')else r)for k,x in l.items()})
        if j==0:print(key,kind,match,primary,'part',j,'accepted',ok.mean(),'error',err,flush=True)
    details.update(error=err,mirror=g.equal,check=g.error,axis=g.checkshort)
    out=aggregate(tag,details,variables,run)
    for row in out:
        if row['guard']==5.:print(key,kind,match,primary,row['method'],row['A']-row['null'],row['B']-row['null'],row['A_ess'])
if __name__=='__main__':
    tag,specs,power,repeat,modes=sys.argv[1:6]
    cases=specs.split(',')
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cases))
    key,kind,vis,law,match,primary=cases[j].split('_')
    assess(tag,key,kind,vis,law,int(match),int(primary),rep,int(power),int(repeat),modes.split(','))
