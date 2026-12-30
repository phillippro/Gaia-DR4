"""Survey index with one reference selection for each distinct target.
Retain the original reference values for comparison. The rows are not
exchangeable measurements of occurrence. Separate three blended controls.
"""
from robust_summary import *
from functools import lru_cache
@lru_cache(None)
def grab(tab):
    return read('results/'+tab+'.csv')
def single(tab,**kw):
    rows=[r for r in grab(tab) if all(r[k]==str(v) for k,v in kw.items())]
    assert len(rows)==1,(tab,kw,len(rows))
    return rows[0]
def select(r,tab,desc,why,cols='BF_A0 BF_B0 BF_AB_A',code='reference',warn=False,**key):
    a=single(tab,**key)
    for label,col in zip(('A0','B0','AB_A'),cols.split()):
        r[label]=float(a[col])
    r.update(source='results/'+tab+'.csv',definition=desc,note=why,selection=', '.join(k+'='+str(v) for k,v in key.items()),
        classification=code,numeric_check=int(warn))
    if 'n_A' in a:
        assert (int(r['Gaia_A']),int(r['Gaia_B']))==(int(a['n_A']),int(a['n_B']))
    return r
def start(k,name,category,pa,pb,n1,n2,r=None):
    return dict(id=k,system=name,sample=category,period_days='%d–%d'%(pa,pb),Gaia_A=int(n1),Gaia_B=int(n2),
                ref_B0=None if r is None else r['BF_B0'],ref_AB_A=None if r is None else r['BF_AB_A'])
def initial():
    from overview import records
    old=records();summary('overview_initial',old)
    return old
def changes(rows):
    # Do not combine a satellite velocity likelihood with a later RV
    # re-integration unless that exact joint calculation exists.
    out=[]
    for v in rows:
        k=v['id']
        z=v.copy()
        z.update(selection='Initial comparison',classification='reference',numeric_check=0)
        if k in ['206893','984','190406']:
            target,lbl,desc,note={
                '206893':('archive206','arch','22 GRAVITY fields, known c and B spectra','Several c fields are poorly localized. Compare the alternative night calibrations.'),
                '984':('h984early','main','GRAVITY fields and companion velocities','Includes an assumed 1 km/s uncertainty on the external velocity zero point.'),
                '190406':('hr7672','main','Reconstructed GRAVITY fields','Compare the reconstructed positions with the initial HR 7672 measurements.')}[k]
            sel=dict(key=target,case='adapt',tag=lbl,working=1)
            a=single('sky_velocity',**sel)
            select(z,'sky_velocity',desc,note,'A0_mid B0_mid AB_A_mid',warn=int(a['warning']),**sel)
        if k in ['4747','72946','13724']:
            target,case,note={
                '4747':('cal','main','Compare the independent calibration of the B velocities and the stellar aliases.'),
                '72946':('h72946','adapt','The companion spectra and the two TESS apertures require separate checks.'),
                '13724':('hd13724','bothfix20','Sensitivity to the drift model. Compare omission of the affected CORALIE night.')}[k]
            sel=dict(key=target,case=case,label='nominal')
            tab='stellar_combined'
            desc='GRAVITY fields and separate integration of stellar RV modes'
            if k!='13724':
                tab='spectrum_alias_joint'
                sel['spec']='catalog_1000' if k=='4747' else 'H_source_1'
                desc='GRAVITY fields, stellar velocity aliases and companion spectroscopy'
            a=single(tab,**sel)
            select(z,tab,desc,note,
                   'A0 B0 AB_A',code='sensitivity' if k=='13724' else 'reference',warn=int(a['warning']),**sel)
        if k=='hip64892':
            select(z,'hip64892_update','78 accepted Hipparcos scans','The alternative scan assignment has very similar evidence.',
                   'BF_A0 BF_B0 BF_ABA',variant='J',test='base')
        if k=='42581':
            z.update(A0=None,B0=None,AB_A=None,classification='binary control',definition='Initial single-B screen superseded',
                     note='Ba and Bb form a known binary. Use the dedicated inner-orbit comparison.',numeric_check=1)
        if k=='cd':z.update(classification='spectrum dependent',note='The velocity evidence depends strongly on the treatment of line shape. See the 22-night comparison.')
        if k=='k1':z.update(classification='curvature',note='An extended period range detects curvature. Alternative calibration models also fit it.')
        if k=='al189':z.update(classification='sensitivity',note='The target is the longer-period interval. Binary and calibration controls matter.')
        if k=='4113':z.update(note='C is the target. The reference includes the established inner planet.')
        out.append(z)
    return out
def paired():
    out=[]
    for t in read('paired/targets.csv'):
        k=t['key'];a=single('paired_odds',case=k)
        z=start(k,t['name'],'Paired',10,300,a['n_A'],a['n_B'],a)
        desc='Two absolute tracks, plus any available imaging or velocities'
        why=t['note'] if 'note' in t else 'The mass classification is conditional.'
        case=k
        if k in ('2m0219','j1707'):
            case+='-nss';desc='Condition on the catalogued period and eccentricity of A'
            why='A fitted sky ellipse absorbs the known signal on A. The catalogue uses these same Gaia measurements.'
        if k=='g210':why='A narrower search is informative at high mass. The broad ratio averages over small or undetectable signals.'
        r=single('paired_odds',case=case)
        select(z,'paired_odds',desc,why,warn=int(r['caution_B']) or int(r['flag_A0']),case=case)
        if k=='hd89744':
            select(z,'matched_hd89744','Known stellar planets b and c plus paired tracks and Hipparcos',
             'Matched sky amplitudes. The integral for an extra stellar planet is sensitive to numerical resolution.',
             'A0 B0 AB_A',code='sensitivity',warn=True,case='hd89744-ground-hip-matched-withc-java')
        if k=='hd221356':
            select(z,'contrast_summary','D with a separate 21-day astrometric term','Five B transits have strong image gradients. The published short orbit is sensitive to their deletion.',
                   'A0 broad_B0 broad_AB_A',code='sensitivity',case='hd221356-hip-ground-smallA-nss')
        if k=='scr83':
            select(z,'dipd_summary','Shared image samples with correlated residuals',
                   'The same detector samples occur in both archives. Check the alternative two-peak fits.',
                   'A0 B0 AB_A',code='sensitivity',case='scr83-freeR')
        z.update(A_id=t['a_id'],B_id=t['b_id'])
        out.append(z)
    return out
def extended():
    good=[];stress=[]
    for r in grab('extended_survey'):
        k=r['key'];t,=[a for a in read('extended/targets.csv') if a['key']==k]
        z=start(k,r['name'],'Extension',10,300,r['n_A'],r['n_B'],r)
        z.update(A_id=t['a_id'],B_id=t['b_id'])
        select(z,'extended_survey',('Catalogued short orbit included' if '-nss' in r['case'] else 'Two absolute tracks'),
             t['note'],warn=int(r['caution_B']),case=r['case'])
        if r['usable']!='1':
            z.update(classification='blended control',note='A test of blended measurements only. Excluded from the survey count.')
            stress.append(z);continue
        if k in ['hd107692','hd37216']:
            case=k+'-hip-ground-smallA-aged'+('-flagW-gBroad' if k=='hd107692' else '')
            r1=single('contrast_summary',case=case)
            note=('The 4–5 Jupiter-mass feature is sensitive to a single asymmetric image.' if k=='hd107692' else
                  'The adopted 80 Jupiter-mass scale is near the stellar boundary. Check the seven-day stellar modulation.')
            desc='Stellar RVs, Hipparcos, fixed companion mass of 80 Jupiter masses'
            if k=='hd107692':desc+=', image gradient model'
            select(z,'contrast_summary',desc,note,'A0 broad_B0 broad_AB_A',code='sensitivity',
                   warn=int(r1['star_flag']) or int(r1['moon_flag']),case=case)
        if k=='g239':
            s=dict(case='g239-hip-ground-faint-smallA',law='bad200')
            a=single('marginal_moon',**s)
            select(z,'marginal_moon','Two absolute tracks, images, Hipparcos, Keck HIRES and SOPHIE',
             'The mass favors a low-mass star. Using CLS instead of the other Keck reduction changes A/0 from 2.38 to 1.11. The two satellite tests stay near 0.9.',
             'A0 B0 AB_A',code='mass boundary',warn=int(a['warn']),**s)
        if k=='bcir':
            select(z,'anchor_summary','Two absolute tracks and Hipparcos','L1. Compare the fixed-mass sensitivity analysis.',
                   'A0 B0 AB_A',warn=True,case='bcir-hip')
        good.append(z)
    assert len(good)==11 and len(stress)==3
    return good,stress
def doubles():
    z=start('luh16','Luhman 16 AB','Two dwarfs',10,300,56,50)
    select(z,'twin_odds','Two Gaia tracks, 49 relative images and 11 velocities','Both hosts are brown dwarfs. Includes the 2018, 2019 and 2022 HST visits. Astrometric calibration affects the long period solution.',case='extended')
    w=start('indi','ε Indi Ba/Bb','Two dwarfs',10,180,57,45)
    select(w,'indi_odds','Absolute tracks and 101 relative coordinates',
        'The two hosts are Ba and Bb. The 83 observations of the distant star constrain the distance separately.',
        'A0 B0 AB_A',case='full',law='physical')
    w.update(A_id='6412596012147286784',B_id='6412596012148550528')
    return [z,w]
def identifiers(rows):
    # Verify every source identifier against the actual input readers.
    ids={r['key']:r for r in grab('gaia_replay')}
    pairs={
        'cd':'spectral/astro/ingest.py 2885863400349980288 2885863400350524160',
        'scr':'resolved/prepare.py 6439125097427143808 6439125097428575360',
        'al189':'al189/wrap.py 4649547357748828672 4649547258951535232',
        'k1':'wide/prepare_wide.py 4992138830007506048 4992141475709008128',
        'g1048':'wide/prepare_wide.py 5125414998097353600 5125415028162047488',
        'm1510':'wide/prepare_wide.py 6212595980928732032 6212595980924278144',
        'j1559':'multiples/prepare.py 1384769474242031616 1384769478538401280',
        'j1633':'multiples/prepare.py 5809399363316632064 5809399363316630912',
        'luh16':'twins/prepare.py 5353626573566855040 5353626573563200384',
        'indi':'indi/prepare.py 6412596012147286784 6412596012148550528'}
    for r in rows:
        k=r['id']
        if k in pairs:
            path,a,b=pairs[k].split()
            if k=='indi':path='indi/inputs.csv'
            content=(D/path).read_text()
            assert a in content and b in content
            r.update(A_id=a,B_id=b,ids_source=path)
        elif r['sample']=='Imaging':
            a=ids['pztel' if k=='174429' else k]
            assert int(a['baseline'])==int(r['Gaia_A'])
            r.update(A_id=a['source_id'],ids_source='results/gaia_replay.csv')
        else:
            r.update(ids_source=('paired/' if r['sample']=='Paired' else 'extended/')+'targets.csv')
        r.update(against_primary='Ba' if k=='indi' else 'A',
                 companion='Bb' if k=='indi' else 'C' if k=='4113' else 'D' if k=='hd221356' else 'B')
        assert r['A_id'].isdigit() and (bool(r.get('B_id'))==bool(int(r['Gaia_B'])))
def repeated(rows):
    # Replace the flagged low-resolution calculations with the focused
    # integrals of the *same* priors, including a closure check.
    assignments={'bcir':'cir','hd37216':'hy','j1520':'j15','hd89744':'bc'}
    for z in rows:
        k=z['id']
        if k not in assignments:continue
        sel=dict(key=assignments[k],run='focus')
        q=single('renew_odds',**sel)
        assert z['selection'].find(q['case'])>=0
        note=z['note']
        if int(q['cautious']):note+=' The satellite-only comparison repeats well. Terms involving the additional stellar orbit remain numerically sensitive.'
        select(z,'renew_odds',z['definition'],note,'A0 B0 AB_A',code=z['classification'],warn=int(q['cautious']),**sel)
def more():
    target={t['key']:t for t in read('cold/targets.csv')}
    out=[]
    for v in grab('cold_index'):
        k=v['key'];a=target[k]
        assert (v['A_id'],v['B_id'])==(a['a_id'],a['b_id'])
        title=v['companion']+' / '+v['name']
        label={'w05':'HIP 2397 B','w07':'HD 8291 / HIP 6407 B','w13':'HD 76945 / J0900+3205',
            'w14':'HIP 54597 / J1110−2925',
            'w21':'HIP 66074 / G 255−34 B','w25':'GJ 618.1 B / J1620−0416','w34':'USco 1610−1913 B'}.get(k,title)
        z=start(k,label,'Wide sample',10,300,v['n_A'],v['n_B'],v)
        z.update(A_id=a['a_id'],B_id=a['b_id'],ids_source='cold/targets.csv',against_primary='A',companion='BC'if k=='w02'else 'B')
        note=v['alert'] or 'Mass estimates and association require independent checks.'
        extra={'w02':'Use this as a photocentre test for the unresolved pair.',
          'w05':'The primary has a large velocity signal. The linked fit includes Hipparcos.',
          'w07':'B is a resolved L+T pair. A is itself a single-lined spectroscopic binary.',
          'w13':'The 44-day binary and long curvature belong to A. See the independent curvature comparisons.',
          'w14':'The giant and the shallow photometric events require separate stellar tests.',
          'w16':'The expanded fit includes the fainter Gaia velocity measurements.',
          'w21':'See the linked eccentric stellar orbit with Hipparcos and optical velocities.',
          'w25':'A 46-day stellar feature depends on velocity extraction and covariance.',
          'w32':'Removing one double window leaves the satellite result nearly unchanged.',
          'w34':'See the separate K2, Keck and Gaia models of the inner binary on A.'}.get(k,'')
        if extra:note+=' '+extra
        desc='Two scan series'
        if int(v['nrv']):desc+=f" and {v['nrv']} Gaia velocities"
        if 'nss'in v['case']:desc+=', with a published nuisance ephemeris'
        if 'jerk'in v['case']:desc+=', with a broad acceleration prior'
        code={'blend':'blended control','unreliable':'flagged companion','neighbour':'nearby source','qualified':'qualified','standard':'reference'}[v['status']]
        select(z,'cold_index',desc,note,code=code,warn=bool(v['flags']),key=k)
        out.append(z)
    assert len(out)==34 and sum(r['classification']=='blended control'for r in out)==1
    return out
def run():
    e,bad=extended()
    rows=changes(initial())+paired()+e+doubles()
    for z in rows:
        assert (D/z['source']).exists()
        assert (int(z['Gaia_B'])>0)==(z['sample']!='Imaging')
        if z['B0'] is None:assert z['id']=='42581'
        else:assert all(isfinite(float(z[k])) and float(z[k])>0. for k in ('A0','B0','AB_A')),z
    assert len(rows)==len({r['id'] for r in rows})==len({r['system'] for r in rows})==55
    identifiers(rows+bad)
    ids=[r[k] for r in rows+bad for k in ('A_id','B_id') if k in r]
    assert len(ids)==len(set(ids))==96
    summary('overview_55',rows)
    repeated(rows)
    rows+=more()
    for z in rows+bad:
        z['scientific_rank']=int(z['classification']!='blended control' and z['id']not in ('cd','42581'))
    assert len(rows)==len({x['id']for x in rows})==len({x['system']for x in rows})==89
    ids=[r[k]for r in rows+bad for k in ('A_id','B_id')if r.get(k)]
    assert len(ids)==len(set(ids))==164
    assert sum(x['scientific_rank']for x in rows)==86
    checks=[]
    for key,q in list(group(rows,'sample').items())+[(('All',),rows)]:
        u=[r for r in q if r['B0'] is not None]
        checks.append(dict(sample=key[0],systems=len(q),absolute_both=sum(int(r['Gaia_B'])>0 for r in q),
                           Gaia_A=sum(int(r['Gaia_A']) for r in q),Gaia_B=sum(int(r['Gaia_B']) for r in q),
                           factors=len(u),ranked=sum(x['scientific_rank']for x in q),blended=sum(x['classification']=='blended control'for x in q),caution=sum(int(r['numeric_check']) for r in u)))
    for z in checks:print(z)
    summary('overview',rows);summary('overview_blended',bad);summary('overview_counts',checks)
if __name__=='__main__':run()

