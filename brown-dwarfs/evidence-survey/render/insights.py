"""Checked views shared between the offline report, print and Markdown."""
from evidence import *
def counts():
    data=coverage()
    v=one('overview_counts',sample='All')
    ans=dict(N=len(data),X=sum(a['Gaia_B']>0 for a in data),
             A=sum(a['Gaia_A']for a in data),B=sum(a['Gaia_B']for a in data),
             n=sum(a['B0'] is not None for a in data),
             caution=sum(int(a['numeric_check'])for a in data if a['B0'] is not None))
    for k,vv in zip('N X A B n caution'.split(),'systems absolute_both Gaia_A Gaia_B factors caution'.split()):
        assert int(v[vv])==ans[k]
    ans.update(total=ans['A']+ans['B'],primary=ans['N']-ans['X'])
    assert len(list(a for a in data if a['B0'] is None))==1
    return ans
def matched():
    tests=[('common','Shared orbit range','Both assignments must pass the same size cuts. The allowed period depends on eccentricity and the outer orbits.'),
           ('long','470–540 days','This interval was chosen after seeing the data. The geometrical cuts are lifted for the transfer.'),
           ('exact','277.59 days','This test specifies a period and a 1.2–2.6% fractional mass around B. It asks about that particular signal.')]
    rows=[]
    for w,label,note in tests:
        t=one('matched_attribution',key='archive206',case='adapt',window=w)
        h=one('assign_temper',window=w)
        d=dict(name=label,window=w,note=note,**numbers(t,'A0 B0 lnBA lnBA_lo lnBA_hi gaia hip rv image_c caution geometric_BA'),
               **numbers(h,'factor_A factor_B factor_BA factor_revBA aug_A aug_B aug_BA aug_revBA'))
        assert abs(sum(d[k]for k in ('gaia','hip','rv','image_c'))-d['lnBA'])<1.e-6
        assert abs(math.log(d['geometric_BA'])-d['lnBA'])<1.e-5
        rows.append(d)
    return rows
def profiles():
    labels=[('vel','Rigid spectrum','Fit one shift of a fixed rest spectrum per date.'),
      ('fixed','Free shapes, fixed slopes','Fit changes in line width and asymmetry. Assume neither affects the velocity after fitting the pixels.'),
      ('even','Width only','Allow velocity to track the even line change only.'),
      ('skew','Asymmetry only','Allow velocity to track the odd line change only.'),
      ('joint','Both responses','Infer the response of the velocity to both line changes with their errors and covariances.'),
      ('nl5X','Nonlinear fit','Iterate the spectrum and the two shape terms at the pixel level, then fit the two responses.'),
      ('obsFullX','Observer frame','Add templates fixed at terrestrial wavelengths, then fit both responses.'),
      ('extX','External spectrum','Use an external synthetic spectrum to determine the line shapes and fit both responses.')]
    out=[]
    for k,label,note in labels:
        a=one('cd_doppler',case=k)
        r=dict(key=k,name=label,note=note,**numbers(a,'A0 B0 ABA BA mixed lo hi peak170 alias Kb50 slopeOdd50_0'))
        assert r['lo']<=r['mixed']<=r['hi']
        out.append(r)
    return out
CLABELS=[('published','Published RVs'),('standard','Rigid spectrum'),('d50_s075','Empirical shapes'),('nl5','Nonlinear fit'),
         ('obsFull','Observer frame'),('ext_wide','External spectrum')]
def templates():
    rows=[]
    for held,desc in [('same','21 shared nights'),('all','All available nights'),('no_low','Omit four lows')]:
        g=[]
        for tag,label in CLABELS:
            u=one('cd_clock_protected',extraction=tag,held=held,mode='none')
            v=one('cd_clock',extraction=tag,held=held,slopes=int(tag not in ('published','standard')))
            assert int(v['n'])==1+int(u['rank'])
            assert abs(f(v,'ln_one')-f(u,'change_one'))<.001
            g.append(dict(name=label,tag=tag,n=int(v['n']),**numbers(u,'K_one sd_one sd_noise_one sd_shape_one K_long sd_long K_short sd_short odd_one change_one'),
                kprior=f(v,'K_one'),sdprior=f(v,'sd_one')))
        if held=='same':assert all(a['n']==21 for a in g)
        rows.append(dict(name=desc,key=held,entries=g))
    return rows
def colors_data():
    labels=[('fit','Baseline fit'),('tight','Clearer pixels'),('observer','Observer model'),('broad','Wider errors'),
            ('long','Long wavelengths'),('short','Short wavelengths'),('independent','Omit reddest order')]
    out=[]
    for keep,title in [('full','All 22 nights'),('no_low','Omit four lows')]:
        g=[]
        for k,name in labels:
            r=one('cd_color_nonlinear',name=k,stage='raw',window=keep)
            g.append(dict(key=k,name=name,pixels=int(r['pixels']),**numbers(r,'temperature temperature_sd dates')))
            assert f(r,'temperature')-f(r,'temperature_sd')>=-80. and f(r,'temperature')+f(r,'temperature_sd')<=50.
        x=one('cd_color_offset',model='base',part='all')
        p=one('cd_color_period',name='base',variable='temperature',search='slow')
        out.append(dict(name=title,held=keep,rows=g,exceed=int(x['as_extreme']),trials=int(x['controls']),
                 peak=f(p,'period'),tail=f(p,'p_independent')))
    return out
def fast():
    return [dict(name=label,**numbers(one('cd_spin',case=i,reference='no'),'slow fast margin flat_margin days hours'))
        for i,label in [(0,'Published RVs'),(2,'Rigid spectrum'),(5,'Both slit positions'),(6,'Odd shape'),(9,'Fixed correction')]]
def hold_data(traces=False):
    systems={a['id']:a for a in coverage()};out=[]
    for a in get('held_gaia',model=0):
        k=a['hd'];s=systems[k]
        t=one('held_scale',hd=k)
        n=int(a['n'])
        z=dict(hd=k,system=s['system'],id=s['A_id'],n=n,ref=s['Gaia_A'],
             **numbers(a,'rank obs after p_chi p_peak p277 p500 p470_540 p_peak_min p_peak_max'),
             **numbers(t,'frac_tail scale50 chi_tail'))
        if traces:
            r=get('held_gaia_curves',hd=k,model=0)
            assert len(r)==n==len({a['transit']for a in r})
            assert all(abs(f(a,'data')-f(a,'resid')-f(a,'mean'))<1.e-7 for a in r)
            z['trace']=[[round(f(v,t),6) for t in ('time','data','mean','resid','err','model_sd','q025','q975')] for v in r]
        out.append(z)
    assert len(out)==13
    return sorted(out,key=lambda x:(x['hd']!='206893',int(x['hd'])))
def sweep():
    r=load('held_transfer')
    def key(x):return (x['hd'],f(x,'period_days'),f(x,'amp'),f(x,'J'))
    span={key(v):v for v in get('held_transfer_rates',tag='series')}
    assert len(r)==len(span)==1664==len(set(key(x)for x in r))
    out=[]
    for x in r:
        h,p,a,j=key(x)
        s=span[key(x)]
        assert f(x,'recover')<=f(x,'det') and f(s,'recover')<=f(s,'det')
        assert abs(f(s,'det')-f(x,'series_det'))<1.e-6
        out.append([h,p,a,round(1000*j)]+[round(f(x,t),7) for t in
            'classify series_classify det series_det recover series_recover star_MJ moon_MJ star_13 moon_10pct flag'.split()]+
             [round(f(s,'det_lo'),5),round(f(s,'det_hi'),5)])
    return out
def pairs():
    rows=[]
    for q in load('pair_peak_test'):
        r=dict(key=q['key'],name=q['name'],**numbers(q,'m_host_Mj period delta interval_upper interval_lower interval_cannot grid_p_normal any_p_normal period_10 period_30 period_100 planet_period_100 sign_period_100'))
        assert r['interval_cannot']==(r['delta']>r['interval_upper']+1.e-6)
        rows.append(r)
    assert len(rows)==25
    return sorted(rows,key=lambda x:-x['period_100'])
def explore(d):
    d.update(counts=counts(),hd=matched(),profiles=profiles(),templates=templates(),fast=fast(),
              hold=hold_data(True),sweep=sweep(),pairs=pairs(),color=colors_data())
    return d
if __name__=='__main__':
    d=explore({})
    print(d['counts'],len(json.dumps(d,allow_nan=False)))

