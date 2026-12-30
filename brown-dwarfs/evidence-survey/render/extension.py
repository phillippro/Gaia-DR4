"""Joint checks beyond the reference index, from the released tables.

Wide-pair injections and changes to the stellar and companion evidence
are read exactly once and shared across all three views.
"""
from evidence import *
DAY='30 December 2026'
BANDS=[('one','1.2608'),('two','1.7799')]
STARS=dict(futau='FU Tau',lp465='LP 465−70',w11='J0207+1355',w28='Wolf 1554',w32='TYC 813-243-1')
BNAMES=dict(lp216='LP 216−41',w12='LP 312−49',w26='HD 149361',w32='TYC 813-243-1',w33='J1316+5735')
FAMILIES=dict(emp='Empirical',external='Synthetic',soft='Smoother',hard='Sharper',limb0='No limb darkening',limb9='Strong limb darkening',vs8='Rotation at 8 km/s',vs11='Rotation at 11 km/s')
TEMPLATES={'pub':'Published velocities','gl':'Gl 752 spectrum','j1':'J1 spectrum','w21':'w21 spectrum'}
SITES={'w23':'J1351','w30':'J2325','w33':'J1316'}
def base_info():
    data=coverage()
    ranked=[a for a in data if int(a['scientific_rank'])]
    separate=[a for a in data if not int(a['scientific_rank'])]
    assert {a['id']for a in separate}=={'cd','42581','w30'}
    assert len(ranked)==int(one('overview_counts',sample='All')['ranked'])
    return len(ranked),max(ranked,key=lambda r:r['B0']),max(ranked,key=lambda r:r['AB_A'])
def surveys():
    q={r['id']:r for r in coverage()}
    out={}
    for r in load('cold_index'):
        k=r['key']
        c=q[k]
        assert c['A_id']==r['A_id'] and c['B_id']==r['B_id']
        for x in ('A','B'):assert int(r['n_'+x])==c['Gaia_'+x]
        out[k]=dict(id=k,short=r['name'],system=c['system'],status=c['classification'],
                   a=c['Gaia_A'],b=c['Gaia_B'],note=c['note'],risk=int(c['numeric_check']),
                   **numbers(r,'sep M_B paired nrv prior_mB95 post_mB95'),
                   **numbers(c,'A0 B0 AB_A'),trials={})
    assert len(out)==34
    for r in load('cold_injections'):
        d=out[r['key']]
        kind='_'.join((r['setting'],str(int(f(r,'lo'))),r['label']))
        assert kind not in d['trials']
        # Three rates are oracle comparisons and blind search. Never
        # compare forced_host with a false-alarm probability.
        assert f(r,'n')==2048 and abs(f(r,'period')*2048-f(r,'recover'))<1.e-5
        assert f(r,'period')<=f(r,'site') and f(r,'planet_period')<=f(r,'planet')
        d['trials'][kind]=[round(f(r,s),9)for s in
            'm alpha forced_host forced_B site period wrong_B planet_period sign_period'.split()]
    for x in out.values():
        assert len(x['trials'])==54
        assert x['M_B']>0 and x['prior_mB95']>0
    return out
def survey_stats(t):
    q=list(t.values())
    assert sum(a['paired'] for a in q)==1981 and sum(a['nrv']for a in q)==709
    ratio=[r['post_mB95']/r['prior_mB95'] for r in q]
    z={k:[min(r[k]for r in q),max(r[k]for r in q)]for k in ['B0','AB_A']}
    rows=[]
    for mode,lab in [('1MJ','1 Jupiter mass'),('f30','3% of B'),('f100','10% of B'),('f200','20% of B')]:
        a=[(r,l,r['trials']['shared_'+l+'_'+mode])for r in q for l in ('10','30','100')]
        k,l,m=max(a,key=lambda v:v[-1][5])
        rows.append(dict(mass=lab,winner=k['short'],id=k['id'],p=l,max_count=round(m[5]*2048),
            median_host=statistics.median(v[2][2]for v in a),
            median_moon=statistics.median(v[2][3]for v in a),
            median_blind=statistics.median(v[2][5]for v in a)))
    assert [rows[i]['max_count']for i in [0,2,3]]==[4,126,1251]
    return dict(**z,ratio=[min(ratio),statistics.median(ratio),max(ratio)],rows=rows)
def tracks(sel='all'):
    rows=[]
    for code,lab in TEMPLATES.items():
        base={'kind':code,'vis':sel,'law':'high','case':'plate'}
        def pick(t,m=0):return one('infrared_change',**base,matched=m,test=t)
        out=dict(id=code,name=lab,vis=sel)
        for n,k,m in [('A','A0',0),('B','B0',0),('AB','bothA',0),('match','BA',1),('MA','A0',1),('MB','B0',1)]:
            z=pick(k,m)
            out[n+'before']=f(z,'previous');out[n]=f(z,'result')
            if n=='match':out['warn']=int(z['flag'])
        assert abs(out['match']-out['MB']/out['MA'])<.00001
        rows.append(out)
    return rows
def aliases():
    out=[]
    for code in ['pub','gl']:
        for vis in ['all','clean']:
            for band,label in BANDS:
                method='focus' if code=='pub' and band=='one' else 'alias'
                r=one('sdss_'+method+'_change',kind=code,vis=vis,band=band,case='plate')
                z=numbers(r,'before after multiplier initial_fraction final_fraction jack peak support_after')
                assert abs(z['after']/z['before']-z['multiplier'])<1.e-6
                out.append(dict(period=label,kind=code,vis=vis,warning=int(r['flag']),**z))
    return out
def ir():
    data=[]
    for k,name in STARS.items():
        rows=get('sdss_joint_selected',key=k,mode='native')
        a=next(r for r in rows if r['method']=='cal')
        before=next(r for r in rows if r['method']=='gaia')
        rv=len(get('sdss_field_visits',key=k))
        data.append(dict(id=k,name=name,IR=rv,before=f(before,'BF_A0'),beforeMoon=f(before,'BF_AB_A'),
               note=a['caution'],**numbers(a,'BF_A0 BF_B0 BF_AB_A A_epochs B_epochs nrv'),
               alternatives={r['method']:numbers(r,'BF_A0 BF_AB_A')for r in rows}))
    assert sum(r['IR']for r in data)==19
    return data
def optical():
    out=[]
    for k,x in BNAMES.items():
        r=one('sdss_op_combined',key=k)
        d=dict(id=k,name=x,**numbers(r,'coadds red original_AB_A update_AB AB_A unit_low unit_high prior_IR update_IR combined qualified warning'))
        assert abs(d['original_AB_A']*d['update_AB']-d['AB_A'])<1.e-7
        assert abs(d['update_AB']-1)<.01
        out.append(d)
    assert sum(x['red']for x in out)==49 and sum(x['coadds']for x in out)==11
    return out
def times():
    out=[]
    for clock in ('p9','p14'):
        d=dict(id=clock)
        if clock=='p9':
            w=one('selected_channels',group='data',selection='B')
            d['loss']=[['B',f(w,'B_loss'),f(w,'B_error')],['Neighbour N',f(w,'N_loss'),f(w,'N_error')],['B + N',f(w,'total_flux'),f(w,'total_sd')]]
            d.update(period=f(w,'P'),h=24*f(w,'duration'),score=f(w,'B_z'),
                     tail=[f(one('reopened_null',scheme=y,stat='max'),'p') for y in ('0.45','2')])
        else:
            d['loss']=[]
            for group,title in [('old','Original'),('new','Restored'),('all','All windows')]:
                q=one('reopened_ranks',mode='joint',base='line',shape='box',rule='all',channel='B',group=group)
                d['loss'].append([title,f(q,'loss'),f(q,'err')])
            w=one('tess_transits',key='w33')
            d.update(period=f(w,'P'),h=24*f(w,'duration'),score=f(w,'normal'),
                     tail=[f(w,'p_short'),f(w,'p_long')])
        for model in ['free','tied']:
            r=one('forced_phases',tag='phaseExact',site='B',key=clock,test='default',variant='main',subset='all',model=model)
            d[model]=numbers(r,'measured error rank_exact field_p factor')
        d['sky']={}
        for r in get('timing_ranges',clock=clock,rho='0.0'):
            k=r['weight']+'_'+r['e']+'_'+r['mass']
            if k in d['sky'] or r['weight'] not in ('free','flux'):continue
            a=numbers(r,'optical sky_bothA_min sky_bothA_max joint_bothA_min joint_bothA_max K50_min K50_max amp50_min amp50_max')
            assert abs(a['optical']-d['free'if r['weight']=='free' else 'tied']['factor'])<.00001
            assert abs(a['sky_bothA_min']*a['optical']-a['joint_bothA_min'])<.00001
            d['sky'][k]=a
        assert 'free_0.0_1.0' in d['sky']
        out.append(d)
    return out
def contrast():
    rows=[]
    for code,name in FAMILIES.items():
        for cap in ['0.5','0.7']:
            v={}
            for m in ['zero','published']:
                r=one('cd_split_replay',source=code,cap=cap,model=m)
                v[m]=numbers(r,'red blue loss critical pair actual trend')
                assert abs(max(v[m]['red'],v[m]['blue'])-v[m]['loss'])<1.e-7
                v[m]['pass']=v[m]['loss']<=v[m]['critical']
            rows.append(dict(code=code,name=name,cap=cap,**v))
    return rows
def hip():
    data={}
    for z in ('B','AB_A','ABT_AT','B_match','T','A','AT_T'):
        r=one('hip54597_four_contrasts',case='check',band='wide',kind='main',relation=z)
        data[z]=numbers(r,'factor ln warning_either unstable_change')
    return data
def extra():
    w=surveys()
    return dict(wide=w,stats=survey_stats(w),infra=tracks()+tracks('clean'),aliases=aliases(),field=ir(),
                optical=optical(),timing=times(),contrast=contrast(),hip=hip())
if __name__=='__main__':
    d=extra()
    print(base_info()[0],len(json.dumps(d,allow_nan=False)))
    print(d['stats'],d['hip'])
    for r in d['timing']:print(r['id'],r['tail'],r['score'],list(r['sky'])[:15])

