"""Audit the newly integrated stellar orbit at Gl 229, including
normalization at both ends of the mass tilt. Use paired log changes and
retain both directions even when the reverse histories are concentrated.
"""
from robust_summary import *
from statistics import mean,stdev
keys='r ali branch'
def go(part=False):
    root=('partial_' if part else '')+'gl_renew'
    tab=stack('tables/gl_renew_*_*_[0-3].csv')
    paths=group(stack('tables/gl_renew_*_*_[0-3]_path.csv'),'seed')
    prev={(int(g['rep']),int(g['j'])):g for g in stack('tables/gl_tilt_[01]_[0-3].csv')}
    assert len(prev)==8
    allow={(i,r,b)for b in ['tilt','revtilt','raw','revraw']for i in range(2 if b.startswith('rev') else 3) for r in range(4)}
    seen={(int(a['ali']),int(a['r']),a['branch'])for a in tab}
    assert len(seen)==len(tab)==len(paths)==len({a['seed'] for a in tab}) and seen<=allow
    if not part:assert seen==allow
    for x in tab:
        u=paths[x['seed'],]
        assert len(u)==int(x['steps']) and int(u[-1]['parents'])==int(x['parents'])
        for i,s in enumerate(u):
            assert i==int(s['k']) and 0.<float(s['beta'])<=1.
            if i:
                assert float(s['beta'])>float(u[i-1]['beta'])
                assert int(s['parents'])<=int(u[i-1]['parents'])
            assert all(0.<=float(s[k])<=1. for k in ['extra','whole','wide','noise'])
        assert float(u[-1]['beta'])==1.
        rev=int(x['branch'].startswith('rev'));r=int(x['r']);bias=int(x['bias'])
        assert int(x['mode'])==1-rev and bias==int(not x['branch'].endswith('raw'))
        assert float(x['eps'])==[0.,.001,.000025][int(x['ali'])]
        src=prev[r,rev];other=prev[r,1-rev]
        def f(k):return float(x[k])
        assert max(f(k)for k in ['low_chart','inverse','init'])<.000005
        assert abs(float(src['base_Z'])-f('original_Z'))<1.e-8
        assert abs(float(src['correction'])-f('tilt0'))<1.e-8
        t=1.-2.*rev
        change=float(u[-1]['ln'])+log(f('retained'))
        val=change+bias*(f('tilt1')-f('tilt0'))
        assert abs(change*t-f('basic'))<1.e-9
        assert abs(f('final_Z')-f('original_Z')-val)<1.e-8 and abs(f('ln')-t*val)<1.e-8
        assert min(f('weight_max'),f('max_parent'))>0. and f('weight_max')<=f('max_parent')+1.e-10
        assert f('ess')+.01>=f('groups')>0 and f('groups')<=f('parents')+.01
        z=t*(float(other['base_Z'])-float(src['base_Z']))
        x.update(restored_change=val*t,old_change=z,minus_old=f('ln')-z,
                 reverse=rev,warn=int(f('groups')<100 or f('max_parent')>.05))
    checks=[]
    for (b,i),g in sorted(group(tab,'branch ali').items()):
        z=dict(branch=b,ali=i,eps=g[0]['eps'],rep=len(g),n=g[0]['n'],moves=g[0]['moves'],
               flagged=sum(int(r['warn'])for r in g))
        join(z,g,'ln basic groups max_parent ess tilt_ess retained mass50 ma50 plx50 p50 e50 m50 K50 alpha50 i50 near wide_below70 wide_low wide_mid elapsed')
        v=floats(g,'ln')
        z.update(logmean=lse(v)-log(len(v)),mean=mean(v),sd=stdev(v) if len(v)>1 else None,spread=max(v)-min(v))
        z['numerical']=int(z['flagged'] or z['spread']>.35)
        checks.append(z)
    over=[]
    for (r,),g in sorted(group(tab,'r').items()):
        z=dict(r=r,old=g[0]['old_change'])
        for name,b in [('forward',{ 'tilt','raw'}),('tilt',{'tilt'}),('raw',{'raw'}),('back',{'revtilt','revraw'})]:
            q=[a for a in g if a['branch'] in b]
            if not q:continue
            y=floats(q,'ln')
            z.update({name:lse(y)-log(len(y)),name+'_median':median(y),name+'_min':min(y),name+'_max':max(y),name+'_n':len(y)})
        if 'back'in z and 'forward'in z:z['gap']=z['back']-z['forward']
        if 'raw'in z and 'tilt'in z:z['gap_mass']=z['raw']-z['tilt']
        over.append(z)
    summary(root+'_runs',tab);summary(root+'_checks',checks);summary(root,over)
    for x in checks:print(x['branch'],x['ali'],x['rep'],*(k+'=%.4g'%x[k] for k in ('logmean','spread','groups_lo','max_parent_hi','mass50_mid')))
if __name__=='__main__':go('--part'in sys.argv)

