"""Combine the J2325 posterior and spectral information once per datum.

The same azimuth and node priors are used across the competing models.
Every added spectral log ratio is paired to its original astrometric
integral, before combining between runs. Masks and grid refinements
remain distinct checks of the same information.
"""
from ground_view import *
from scipy.special import logsumexp
from math import exp,log
import sys
ROOT=S/'cold/rvs_control'
CASES={'armOrbit':32,'armOther':64,'armAngle':8,'armForm':16,'armCheck':8}
GROUP='series form method mirror mask vis scatter weight N nvis step scenario'
PANEL=GROUP+' num pair'
def val(d,k):return np.array([n(x,k)for x in d])
def weight(v):return np.exp(v-logsumexp(v))
def collect(tags):
    data=[];proof=[]
    expected=by(rd(S/'results/bridge_replicates.csv'),'tag form matched method rep contrast')
    for t in tags:
        files=sorted((ROOT/t).glob('arm_*.csv'))
        assert len(files)==CASES[t],(t,len(files))
        for file in files:
            q=rd(file);r=q[0]
            assert r['tag']==t and r['scenario']=='plus'
            unique(q,'scenario model')
            assert len(q)==(3 if r['mirror']=='1'else 4)*(9 if t=='armAngle'else 2)
            for k,e in dict(engine=1.e-6,predicted=3.e-5,check=1.e-5,norm=.12).items():check(q,k,e)
            for u in q:
                u['series']='primary'if t in ('armOrbit','armOther')else t
                assert abs(n(u,'original')+n(u,'rvs')-n(u,'joint'))<1.e-6
                assert abs(sum(n(u,v)for v in ('f20','f30','f40'))-1.)<1.e-7
                assert 0.<=n(u,'order')<=1.+1.e-7 and 0.<n(u,'peak')<=1.
                if u['side']=='0':assert n(u,'fast')==0.
                if u['scenario']=='static':
                    assert n(u,'span1')==n(u,'span2')==0.
            for meta,a in grouped(q,'scenario'):
                v={u['model']:u for u in a};r=a[0]
                prefix=tuple(r[k]for k in 'path form mirror method rep'.split())
                for key,i,j in [('A0','A','null'),('B0','B','null'),('BA','B','A'),('bothA','both','A')]:
                    if i not in v:continue
                    x=n(v[i],'original')-n(v[j],'original')
                    obs=n(expected[prefix+(key,)][0],'ln')
                    assert abs(x-obs)<1.e-6
                    if r['scenario']=='static':assert abs(n(v[i],'rvs')-n(v[j],'rvs'))<1.e-6
            proof.append(dict(tag=t,file=file.name,form=r['form'],method=r['method'],matched=r['mirror'],
               pair=r['pair'],N=r['N'],step=r['step'],rep=r['rep'],records=len(q),
               **{k:np.max(abs(val(q,k)))for k in ['edge','engine','predicted','check','norm','peak','peak_parent','fast','span2']},
               **{k:min(val(q,k))for k in ['ess','ancestor']}))
            data+=q
    output('bridge_rvs_checks',proof)
    return data
def combined(d,nt):
    assert len(d)==4*nt
    orig=val(d,'original');joint=val(d,'joint');w=weight(joint)
    reps=np.array([int(t['rep'])for t in d])
    # Sum over discrete templates first. Do not credit the same
    # trajectory sampled six times as six independent trajectories.
    a=[];b=[];peaks=[];anc=[]
    for i in range(4):
        ok=reps==i
        assert sum(ok)==nt and np.ptp(orig[ok])<1.e-6
        a.append(logsumexp(orig[ok])-log(nt))
        b.append(logsumexp(joint[ok])-log(nt))
        peaks.append(w[ok].sum()*max(val(d,'peak_parent')[ok]));anc.append(1./min(val(d,'ancestor')[ok]))
    a,b=np.array(a),np.array(b)
    weights=weight(b)
    tt=sorted(set(r['num']for r in d))
    t=np.array([sum(t0 for t0,r in zip(w,d)if r['num']==j)for j in tt])
    ret=dict(original=logsumexp(a)-log(4.),joint=logsumexp(b)-log(4.),
        gain=logsumexp(b)-logsumexp(a),sd=np.std(b-a,ddof=1)/2.,nt=nt,
        dominant=tt[t.argmax()],template=t.max(),rep_peak=weights.max(),
        parents_min=1./(weights**2@anc),peak=max(peaks),
        warning=int(max(peaks)>.05 or weights.max()>.43 or weights**2@anc>.01),
        **{k:w@val(d,k)for k in 'edge order F total period short long cap f20 f30 f40 node inner'.split()})
    return ret,a,b
def pool(d,avg=False):
    compare=[];evidence=[]
    external=by(rd(S/'results/bridge_models.csv'),'tag form matched method model')
    for lab,v in grouped(d,GROUP if avg else PANEL):
        nt=len(set(r['pair']for r in v))
        if avg:
            if nt==1:continue
            assert nt==6
            lab.update(num='mean',pair='uniform')
        p={}
        for obj,group in grouped(v,'model'):
            k=obj['model'];a,x,y=combined(group,nt)
            p[k]=a,x,y;r=group[0]
            test=external[r['path'],r['form'],r['mirror'],r['method'],k]
            assert len(test)==1 and abs(a['original']-n(test[0],'ln'))<1.e-6
            evidence.append(dict(**lab,**obj,**a))
        record=dict(**lab,nt=nt,rvsA=p['A'][0]['gain'],rvs0=p['null'][0]['gain'])
        for key,i,j in [('A0','A','null'),('B0','B','null'),('BA','B','A'),('bothA','both','A')]:
            if i not in p:continue
            a,x,y=p[i];b,g,h=p[j]
            joint=a['joint']-b['joint'];parent=a['original']-b['original']
            delta=joint-parent;trials=y-h-(x-g)
            assert abs(delta-a['gain']+b['gain'])<1.e-6
            deleted=np.array([logsumexp(np.delete(y,t))-logsumexp(np.delete(h,t))-
                            logsumexp(np.delete(x,t))+logsumexp(np.delete(g,t))for t in range(4)])
            if lab['scenario']=='static':assert abs(delta)<1.e-7
            values=dict(ln=joint,BF=exp(joint),baseline=parent,increment=delta,factor=exp(delta),
                       err=np.std(trials,ddof=1)/2.,drop=max(abs(deleted-delta)),se_total=np.std(y-h,ddof=1)/2.,
                       flag=max(a['warning'],b['warning']))
            record.update({k+'_'+key:s for k,s in values.items()})
        record.update({k:p['A'][0][k] for k in 'short long cap order'.split()})
        compare.append(record)
    return compare,evidence
def main(part=False):
    tags=[k for k in CASES if not part or len(list((ROOT/k).glob('arm_*.csv')))==CASES[k]]
    d=collect(tags)
    a,b=pool(d)
    if 'armOther'in tags and 'armOrbit'in tags:
        u,v=pool(d,True);a+=u;b+=v
    output('bridge_rvs',a);output('bridge_rvs_models',b)
    if not part:
        checks=[]
        for r in a:
            if r['series']!='armCheck':continue
            match=[t for t in a if t['series']=='primary'and all(r[k]==t[k]for k in 'form method mirror mask vis scatter weight scenario num'.split())]
            assert len(match)==1
            other=match[0];cols=['rvsA','rvs0','increment_A0','increment_B0','increment_bothA']
            checks.append(dict(method=r['method'],scenario=r['scenario'],**{k:n(r,k)-n(other,k)for k in cols}))
        output('bridge_rvs_resolution',checks)
if __name__=='__main__':main('--part'in sys.argv)
