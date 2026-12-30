"""Check independent proposals under the common sky-displacement prior.
Do not replace the physical all-orbit comparison by this auxiliary ratio.
"""
from robust_summary import *
from statistics import mean
def val(r,k):return float(r[k])
def combine(part=False,trial=False):
    stem='gatrial' if trial else 'gafit'
    name=('trial_'if trial else 'partial_'if part else '')+'guided_assignment'
    files=sorted((D/'tables').glob(stem+'_*_[0-9]*csv'))
    rows=[];components=[]
    for p in files:
        if p.name.endswith('_steps.csv'):continue
        r,=read(p);t=read(p.with_name(p.stem+'_steps.csv'))
        assert len(t)==int(r['steps']) and all(x['seed']==r['seed']for x in t)
        assert int(r['trial'])==int(trial) and val(r,'geom')==1.
        if not trial:assert int(r['n'])==16384 and int(r['moves'])==52
        assert val(t[-1],'beta')==1. and all(val(x,'beta')<val(y,'beta') for x,y in zip(t,t[1:]))
        for k in ('parents','groups','peak'):assert val(t[-1],k)==val(r,k)
        assert abs(val(t[-1],'ln')+log(val(r,'valid'))-val(r,'ln'))<1.e-8
        assert abs(val(r,'ln_HK')-val(r,'ln')-float(r.get('vel1',0.))+float(r.get('vel0',0.)))<1.e-8
        assert max(abs(val(r,k)) for k in ('err','jac','delta_check','stellar_check','prior_check'))<1.e-5
        assert abs(val(r,'normalization')-1.)<max(.012,7.*val(r,'norm_se'))
        assert val(r,'norm_incl')<max(.012,7.*val(r,'norm_se'))
        bands=[k[5:]for k in r if k.startswith('rate_')]
        assert abs(sum(val(r,'rate_'+k)for k in bands)-1.)<1.e-8
        r.update(A0=exp(val(r,'ln')),aug_A=exp(val(r,'ln_HK')),
            errnorm=abs(val(r,'normalization')-1.),se_norm=abs(val(r,'normalization')-1.)/val(r,'norm_se'))
        # The occupancy refers to sky and A velocities alone.
        # B spectra are then incorporated over the full population.
        for k in bands:
            item={n:r[n]for n in ('key','case','hd','rep','src','seed','eps','prior')}
            item.update(band=k,fraction=r['rate_'+k],contribution=r['A0']*val(r,'rate_'+k),
                 days=r.get('P_'+k),groups=r.get('ess_'+k),peak=r.get('max_'+k))
            components.append(item)
        rows.append(r)
    assert len(rows)==len({r['seed']for r in rows})
    if not part:assert len(rows)==(4 if trial else 30)
    ref={(r['hd'],r['case']):r for r in read('results/fleet.csv')if r['window']=='common'}
    out=[];freq=[]
    for token,data in sorted(group(rows,'hd case').items()):
        prev=ref[token]
        if not trial and not part:
            assert len(data)==(6 if token[0]=='13724'else 9)
            assert len(set(r['eps']for r in data))==3
        d=dict(hd=token[0],case=token[1],repeats=len(data),source_count=len(group(data,'src')),total=sum(floats(data,'n')),
               A0=mean(floats(data,'A0')),aug_A=mean(floats(data,'aug_A')),B0=prev['factor_B'],aug_B=prev['aug_B'])
        join(d,data,'ln ln_HK A0 aug_A groups peak parents valid support norm_incl errnorm se_norm err jac delta_check stellar_check prior_check vel_eff P q mA mB alpha near3 highA')
        d.update(BA=float(d['B0'])/d['A0'],aug_BA=float(d['aug_B'])/d['aug_A'],
            augmented_low=val(prev,'aug_B_lo')/d['aug_A_hi'],augmented_high=val(prev,'aug_B_hi')/d['aug_A_lo'],
            previous_A=prev['aug_A'],previous_low=prev['aug_A_lo'],previous_high=prev['aug_A_hi'])
        d['warning']=int(int(prev['warn_B']) or d['groups_lo']<100 or d['peak_hi']>.05 or
                      d['ln_HK_hi']-d['ln_HK_lo']>.32 or d['source_count']<2)
        out.append(d)
    for g,y in group(components,'hd case band').items():
        s=dict(zip('hd case band'.split(),g))
        s.update(repeats=len(y),A0=mean(floats(y,'contribution')),occupancy=mean(floats(y,'fraction')))
        join(s,y,'fraction contribution days groups peak')
        freq.append(s)
    for k,v in [('_runs',rows),('_modes',components),('_bands',freq),('',out)]:summary(name+k,v)
    for r in out:print(r['hd'],r['case'],*(k+'=%.4g'%float(r[k])for k in ('aug_A','aug_B','aug_BA','augmented_low','augmented_high','groups_lo','peak_hi','warning')))
if __name__=='__main__':combine('--part'in sys.argv,'--trial'in sys.argv)

