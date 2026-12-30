"""Compare a pair of Keplerians to IAS15 on the epochs of A.

The time-span and survival cuts are simulation diagnostics. No formal
stability prior or independent likelihood for the historical coordinates
is constructed by this reduction.
"""
from path_view import *
import numpy as np
def probability(x,k):
    v=floats(x,k)
    if not v:return ''
    return mean(v)
def quality(g):
    out={}
    for key in ('state_error','rv_check','qr','energy','err_energy'):
        if floats(g,key):out[key+'_max']=max(map(abs,floats(g,key)))
    assert out['state_error_max']<2.e-7 and out['rv_check_max']<1.e-4 and out['qr_max']<2.e-5
    return out
def summarize(v):
    result=[];stages=[]
    for q,g in labels(v,'key label mode'):
        k,t=q['key'],q['label']
        assert t.split('/')[0]==k
        assert len(set(r['seed']for r in g))==6
        assert len(g)==len(set((r['rep'],r['i'])for r in g))
        assert len(set((r['version'],r['eps'])for r in g))==1
        for fld,h in [('all',g),('above3',[r for r in g if float(r['apsis'])>3]),('above5',[r for r in g if float(r['apsis'])>5]),
                      ('below3',[r for r in g if float(r['apsis'])<=3])]:
            if not h:continue
            survivors=[r for r in h if r['survived']=='1']
            have=[r for r in h if r['delta']]
            row=dict(**q,apsis=fld,n=len(h),unique=len({(r['rep'],r['index'])for r in h}),survived=len(survivors),
                      fraction=len(survivors)/len(h),complete=len(have),version=h[0]['version'],eps=h[0]['eps'],**quality(h))
            assert len(have)>=len(survivors)
            st=Counter(r['event']for r in h)
            for e in st:
                if e:row['fail_'+e]=st[e]
            for j in ['sky_max','rv_max','delta_sky','delta_rv','delta','M1','P1','cycles','inner_turns','time','drift','peri']:
                a=np.array(floats(h,j))
                if not len(a):continue
                if j.startswith('delta'):a=abs(a)
                row[j+'05'],row[j+'50'],row[j+'95']=np.quantile(a,[.05,.50,.95])
                row[j+'_max']=a.max()
            if survivors:
                for field in ('cycles','time','inner_turns'):
                    x=floats(survivors,field)
                    row['complete_'+field+'_lo']=min(x)
                    row['complete_'+field+'_hi']=max(x)
            if have:
                for k0,dt in [('all_',have),('kept_',survivors)]:
                    if not dt:continue
                    val=np.array(floats(dt,'delta'))
                    assert len(val)==len(dt)
                    ww=np.exp(val-np.max(val));ww/=ww.sum()
                    row[k0+'within01']=np.mean(abs(val)<.1)
                    row[k0+'within1']=np.mean(abs(val)<1.)
                    row[k0+'logmean']=logavg(val)
                    row[k0+'ess']=1./(ww@ww)
                    row[k0+'weight']=ww.max()
                    row[k0+'warn']=int(len(dt)<100 or ww.max()>.04 or 1./(ww@ww)<150 or len(have)<len(h))
            reps=[]
            for idx,p in labels(h,'rep'):
                s=dict(**q,apsis=fld,rep=idx['rep'],n=len(p),survived=sum(int(r['survived'])for r in p),rate=probability(p,'survived'))
                if floats(p,'delta'):s['logmean']=avg(p,'delta')
                stages.append(s)
                reps.append(s['rate'])
            row['runs']=len(reps);row['lowest']=min(reps);row['highest']=max(reps)
            result.append(row)
    return result,stages
if __name__=='__main__':
    d=stack(prefix+'n13[AD]/*csv')
    assert len(d)==11904
    z,s=summarize(d)
    summary('outer_dynamics',z);summary('outer_dynamics_runs',s)
    if '--spaced' in sys.argv:
        g=stack(prefix+'spacedI/*csv')
        assert len(set(r['seed']for r in g))==24
        z,s=summarize(g)
        summary('hd8291_spaced_dynamics',z);summary('hd8291_spaced_runs',s)
