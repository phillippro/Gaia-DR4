"""Matched-orbit IAS15 on measured dates. Verify normalization, original
dynamics, offset proposal, genealogy and sensitivity to the endpoint.
Keep the independent baseline and the observation subset explicit.
"""
from robust_summary import *
from statistics import mean
keys='origin window host'
measure=['kin','kspec','arc','spec']
def get(row,x):return float(row[x])
def check(r):
    assert r['trial']=='0' and abs(get(r,'kin_zero'))<1.e-8
    assert max(get(r,k)for k in ('native','prior','fields'))<1.e-5
    assert int(r['rep'])%3==int(r['source'])
    assert max(get(r,k)for k in ('order','tolerance'))<.005
    assert get(r,'speed')<.01
    assert get(r,'quad')<.01
    assert r['key']=='archive206' and r['case']=='adapt'
def absolute(r):
    a={k:r[k]for k in 'origin window host rep source n seed'.split()}
    for k in measure:
        d=get(r,k+'_pair')
        a[k]=d
        a[k+'_ratio']=d-get(r,'kin_pair')
        a[k+'_zero']=get(r,k+'_zero')
        a[k+'_delta']=d-a[k+'_zero']
        a[k+'_se']=get(r,k+'_pair_se')
        a[k+'_family']=get(r,k+'_pair_family')
        a[k+'_peak']=get(r,k+'_pair_peak')
    a.update(B=get(r,'B_mas50'),c=get(r,'c_mas50'),A=get(r,'AL_mas50'),
             rv=get(r,'rv_mps50'),companion=get(r,'companion_mps50'),escapes=int(r['escapes']),
             error=max(get(r,k) for k in ('order','tolerance','speed','native','fields','prior','quad')))
    a.update(min_family=min(a[v+'_family'] for v in measure),max_peak=max(a[v+'_peak']for v in measure),
       max_se=max(a[v+'_se'] for v in measure),shift=max(abs(a[v+'_delta'])for v in ('arc','spec')))
    a.update(caution=int(abs(a['kin'])>.10 or a['min_family']<100 or a['max_peak']>.05 or a['max_se']>.10 or a['shift']>.25))
    return a
def run(part):
    data=stack('tables/arcfit_*.csv')
    if not part:assert len(data)==65
    assert len(data)==len({r['seed']for r in data})
    for r in data:check(r)
    diagnostics=list(map(absolute,data))
    root=group([r for r in diagnostics if r['window']=='zero'],'origin source')
    detail=[];stat=[];host=[]
    for r,u in zip(data,diagnostics):
        if r['host']=='0':continue
        sel=r['origin'],r['source']
        if part and sel not in root:continue
        z,=root[sel]
        t={k:u[k]for k in 'origin window host source rep seed'.split()}
        t.update(lnBF=get(r,'lnBF'),base=get(r,'lnBF'),warn=int(u['caution'] or z['caution']),
           weakest=min(u['min_family'],z['min_family']),peak=max(u['max_peak'],z['max_peak']),
           identity=max(abs(u['kin']),abs(z['kin'])),shift=max(u['shift'],z['shift']))
        for m in ('kspec','arc','spec'):
            for suffix in ('','_zero','_ratio'):
                k=m+suffix;t[k]=t['base']+u[k]-z[k]
        # Unlike the paired numerator alone, the ratio also estimates
        # the reference normalization. Report all three estimators.
        t.update(dyn=t['arc']-t['base'],dyn_HK=t['spec']-t['kspec'],HK=t['spec']-t['arc'],
              HK_nom=t['kspec']-t['base'],delta_id=u['kin']-z['kin'])
        if r['origin']=='fleet':
            t.update(orb_prev=get(r,'ln_vel'),check=t['kspec_zero']-get(r,'ln_vel'))
        detail.append(t)
    for k,g in sorted(group(detail,keys).items()):
        if not part:assert len(g)==(2 if k[0]=='nested' else 3)
        row=dict(zip(keys.split(),k));row['runs']=len(g)
        join(row,g,'weakest peak identity shift delta_id check dyn dyn_HK HK HK_nom')
        caution=max(int(z['warn'])for z in g)
        for m in ('base','kspec','arc','spec','spec_zero','spec_ratio','arc_zero','arc_ratio'):
            v=floats(g,m);row[m]=mean(map(exp,v))
            row[m+'_lo']=exp(min(v));row[m+'_hi']=exp(max(v))
            if m in ('base','kspec','arc','spec') and max(v)-min(v)>.32:caution=1
        row['warn']=int(caution or len(g)<2 or max(map(abs,floats(g,'check')),default=0.)>.20)
        stat.append(row)
    for (origin,w),g in sorted(group(stat,'origin window').items()):
        if part and len(g)<2:continue
        a,=[x for x in g if x['host']=='A']
        b,=[x for x in g if x['host']=='B']
        t=dict(origin=origin,window=w,caution_A=a['warn'],caution_B=b['warn'])
        for m in ('base','kspec','arc','spec','spec_zero','spec_ratio','arc_zero','arc_ratio'):
            t[m+'_A']=a[m];t[m+'_B']=b[m];t[m+'_BA']=b[m]/a[m]
            t[m+'_lo']=b[m+'_lo']/a[m+'_hi'];t[m+'_hi']=b[m+'_hi']/a[m+'_lo']
        t.update(change_A=t['spec_A']/t['kspec_A'],change_B=t['spec_B']/t['kspec_B'],
             factor=t['spec_BA']/t['kspec_BA'],warn=max(a['warn'],b['warn']))
        host.append(t)
    name=('partial_' if part else '')+'assigned_dynamics'
    summary(name+'_checks',diagnostics);summary(name+'_runs',detail);summary(name+'_estimates',stat);summary(name,host)
if __name__=='__main__':run('--part'in sys.argv)

