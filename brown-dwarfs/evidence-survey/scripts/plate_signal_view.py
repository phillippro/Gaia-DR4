"""Combine prior-normalized model comparisons across independent scrambles.

Use identical accepted orbits, in the same order, before and after adding
the archival optical positions. Paired differences in log odds carry
far less integration error than either absolute estimate by itself.
"""
from plate_audit_view import *
from math import exp,log
import sys
MAIN='tag key kind vis law matched component primary guard'
CONFIG={'psHost':48,'psOther':32,'psBright':32,'psFaint':32}
def models(r):return ['null','A','B']+(['both']if r['matched']=='0'else [])
def tests(r):
    z=[('A','null','A0'),('B','null','B0'),('B','A','BA')]
    if r['matched']=='0':z+=[('both','A','bothA')]
    return z
def val(g,k):return np.array([n(t,k)for t in g])
def masses(g,k):
    z=np.log(val(g,'mass'))+val(g,k)
    h=logsumexp(z)
    return h,np.exp(z-h)
def quantities(z,g,k):
    S,p=masses(g,k)
    z[k]=S-logsumexp(np.log(val(g,'mass')))
    z[k+'_ess']=1./np.sum(p*p/val(g,k+'_ess'))
    z[k+'_peak']=max(p*val(g,k+'_peak'))
    z[k+'_peakMax']=max(val(g,k+'_peak'));z[k+'_essMin']=min(val(g,k+'_ess'))
    z[k+'_flag']=int(z[k+'_peakMax']>.05 or z[k+'_essMin']<100 or max(p)>.28)
    for t in ('period','m','planet','pA'):z[k+'_'+t]=p@val(g,k+'_'+t)
    return p
def compare(z,g):
    for a,b,k in tests(g[0]):
        u=masses(g,a)[0]-masses(g,b)[0]
        d=val(g,a)-val(g,b)
        sd=np.std(d,ddof=1)/np.sqrt(len(g)) if len(g)>1 else np.nan
        z.update({'ln_'+k:u,'BF_'+k:exp(u),'se_'+k:sd,'min_'+k:np.min(d),'max_'+k:np.max(d),
            'half_'+k:max(abs(val(g,a+'_half')-val(g,b+'_half')))if a+'_half'in g[0]else '',
            'flag_'+k:int(z[a+'_flag']or z[b+'_flag']or not sd<.10)})
def run(full=True,config=CONFIG,prefix='plate',store=True):
    design=[];moves=[];unsupported=[];grid=[];raw=[]
    for tag,total in config.items():
        path=S/'cold/windows'/tag
        data=[r for f in sorted(path.glob('main_*.csv'))for r in rd(f)]
        empty=[r for f in sorted(path.glob('empty_*.csv'))for r in rd(f)]
        if not full and not data:continue
        assert len({r['seed']for r in data+empty})==total,(tag,total,len(data),len(empty))
        for series in (data,empty):
            if not series:continue
            for k in 'check error mirror axis'.split():check(series,k,2.e-5)
        if empty:
            unique(empty,MAIN+' rep')
            for lab,g in grouped(empty,MAIN):
                assert len(g)==8 and max(val(g,'allowed_mass'))==0
                unsupported.append(dict(**lab,reps=8,tested=sum(val(g,'tested')),least=min(val(g,'smallest')),
                    minimum_scale=min(val(g,'minimum_multiplier')),maximum_scale=max(val(g,'maximum_multiplier'))))
        regions=[r for f in sorted(path.glob('region_*.csv'))for r in rd(f)]
        checks=[r for f in sorted(path.glob('update_*.csv'))for r in rd(f)]
        detail=by(checks,MAIN+' rep method model')
        maps=by(regions,MAIN+' rep method')
        for r in data:
            ref=tuple(r[k]for k in (MAIN+' rep method').split())
            assert abs(n(r,'coverage')-n(r,'mass')/(n(r,'N')*n(r,'repeat')))<2.e-7
            if r['guided']=='0' or r['key']=='w23':assert abs(n(r,'norm')-1.)<.02
            if n(r,'guard')==5.:
                z=maps[ref]
                assert abs(sum(val(z,'fraction'))-1.)<1.e-6 and sum(val(z,'support'))==n(r,'used')
                for k in models(r):assert abs(logsumexp(val(z,k))-n(r,k))<2.e-6
        unique(data,MAIN+' rep method')
        for lab,q in grouped(data,MAIN):
            branches={r['method']:sorted(v,key=lambda x:int(x['rep']))for r,v in grouped(q,'method')}
            zero=branches['Gaia']
            assert len(zero)==8
            rec={}
            for s,g in branches.items():
                assert len(g)==8 and all(r['seed']==u['seed']and r['mass']==u['mass']for r,u in zip(g,zero))
                z=dict(**lab,method=s,reps=len(g),draws=val(g,'N')@val(g,'repeat'),valid=int(sum(val(g,'used'))),
                     volume=np.mean(val(g,'coverage')),peak_error=max(max(val(g,k))for k in ('check','axis','mirror','error')))
                for k in models(g[0]):quantities(z,g,k)
                compare(z,g)
                rec[s]=z
                design.append(z)
            for s,g in branches.items():
                if s=='Gaia':continue
                z=dict(**lab,method=s,reps=len(g))
                for k in models(g[0]):
                    d=val(g,k)-val(zero,k)
                    rng=[]
                    for j,r in enumerate(g):
                        ref=tuple(r[i]for i in (MAIN+' rep method').split())
                        t,=detail[ref+(k,)]
                        assert abs(n(t,'gain')-d[j])<2.e-6
                        assert 0.<=n(t,'TV')<=1. and min(n(t,'prior_KL'),n(t,'posterior_KL'))>=-1.e-7
                        rng.append(t)
                    for t in ('TV','prior_KL','posterior_KL','sd'):z[k+'_'+t]=median(rng,t)
                for a,b,k in tests(g[0]):
                    d=val(g,a)-val(g,b)-val(zero,a)+val(zero,b)
                    diff=rec[s]['ln_'+k]-rec['Gaia']['ln_'+k]
                    z.update({'delta_'+k:diff,'factor_'+k:exp(diff),'scatter_'+k:np.std(d,ddof=1)/np.sqrt(len(d)),
                        'lo_'+k:min(d),'hi_'+k:max(d),'flag_'+k:max(rec[s]['flag_'+k],rec['Gaia']['flag_'+k])})
                moves.append(z)
        # These are conditioned on bins of the proposed *B* signal.
        # For a matched experiment the mirrored A mass follows from B.
        for lab,g in grouped(regions,MAIN+' method left right lo hi'):
            z=dict(**lab,reps=len(g),points=sum(val(g,'support')))
            for k in models(g[0]):
                h,u=masses(g,k)
                z[k]=h
                z[k+'_ess']=1./sum(u*u/val(g,k+'_ess'))
                z[k+'_flag']=int(len(g)<8 or z[k+'_ess']<300 or max(u)>.40)
            compare(z,g)
            grid.append(z)
        raw+=data
    if full and config==CONFIG:assert len(design)>=64 and len(moves)>=32
    if not store:return design,moves,unsupported,grid,raw
    for name,g in [('host',design),('change',moves),('unsupported',unsupported),('interval',grid)]:
        if g:output(prefix+'_'+name,g)
    return design,moves,unsupported,grid,raw
if __name__=='__main__':run('--part'not in sys.argv)
