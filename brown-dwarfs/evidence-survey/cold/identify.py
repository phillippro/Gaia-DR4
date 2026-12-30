"""Verify source labels, positions, masses used for scaling, and independent data.
Exclude all A/B sky solutions from the observational likelihood.
"""
from select_list import P,D,S,rd,save
from pathlib import Path
import hashlib,math,sys,csv
import numpy as np
from collections import Counter
O=S.parent/'moons'/'observed';I=P/'input';J=1047.35
def sha(f):
    h=hashlib.sha256()
    with f.open('rb')as fd:
        for b in iter(lambda:fd.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def rows(path):
    with path.open() as f:yield from csv.DictReader(f)
def delta(a,d,b,e):
    s,c=np.cos(np.deg2rad([float(d),float(e)]))
    r=np.hypot(np.sin(np.deg2rad(float(d)-float(e))/2),np.sin(np.deg2rad(float(a)-float(b))/2)*np.sqrt(s*c))
    return 7200.*np.rad2deg(np.arcsin(r))
def lookup():
    g=rd(D/'gaia.csv');ga={r['source_id']:r for r in g}
    xp={r['source_id']:r for r in rd(D/'extended_xp.csv')}
    w=rd(P/'selection.csv');key={r[l+'_id']:r['key']+l for r in w for l in 'ab'}
    assert len(ga)==len(g)==len(key)==68 and set(ga)==set(key)
    mapped={};stars=[];a=rd(D/'aliases.csv')
    for sid in ga:
        x=[r for r in a if r['source_id']==sid]
        if sid=='5452634262730082176':
            assert len(x)==1 and x[0]['probable_match']=='false' and float(x[0]['angular_distance'])<115.
            assert x[0]['original_ext_source_id']=='11102598-2924501'
        else:x=[r for r in x if r['probable_match']=='true']
        mapped[sid],=x
    assert len({r['dr3_source_id'] for r in mapped.values()})==68
    u={r['source_id']:r for r in rd(O/'ucdc.csv') if r['source_id']}
    names={r['dr3_source_id'] for r in mapped.values()}
    ss={r['sourceID_Gaia_DR3']:r for r in rows(O/'ucs_main.csv') if r['sourceID_Gaia_DR3']in names}
    # Verify the selected J2000 positions independently, not by UCS ID alone.
    use_alt={};mass={}
    for r in rows(O/'ucs_main.csv'):
        if r['name']=='HD 253662B':use_alt['w03']=r
    for r in rows(O/'ucs_fundamentalproperties.csv'):
        if r['name']=='HD 253662B':mass['w03']=r
    assert use_alt['w03']['sourceID_Gaia_DR3']==w[2]['a_id']
    orbs=rd(D/'nss_two_body_orbit.csv')
    jerk={r['source_id']:r for r in rd(D/'nss_acceleration_astro.csv')}
    for p in g:
        if not p['parallax']:
            assert key[p['source_id']]=='w14a'
            y=jerk[p['source_id']];assert y['solution_type']=='JerkColour'
            for field in ('parallax','parallax_error','pmra','pmdec'):p[field]=y[field]
    save(I/'perspective.csv',g)
    # DR4 periods are sensitivity conditions only. Refitting B with no
    # period information is a separate experiment in long_search.py.
    want={'w02a':'SB1','w03a':'Orbital','w05a':'AstroSpectroSB1','w07a':'Orbital',
          'w12b':'Orbital','w13a':'AstroSpectroSB1','w16a':'SB1','w21b':'Orbital'}
    given=[]
    for comp,sol in want.items():
        z,=[r for r in orbs if key[r['source_id']]==comp and r['solution_type']==sol]
        given.append(dict(key=comp[:-1],body=comp[-1].upper(),**{k:z[k]for k in ('solution_type','period','eccentricity','t_periastron','semi_major_axis','semi_major_axis_error')}))
    save(I/'nss.csv',given)
    wide={key[v['source_id']][:-1]:v for v in rd(D/'nss_resolved_pair.csv')}
    assert set(wide)=={'w18','w30','w32'} and all(r['source_id_secondary'] not in key for r in wide.values())
    alerts={
     'w01':'Wide association. Elevated A RUWE. Age-dependent mass.',
     'w02':'BC is unresolved. A has SB1 and acceleration solutions. BC treated as one photocentre.',
     'w03':'UCS points to bright A. Identify B from the propagated J2000 position. Unreliable B flag.',
     'w06':'White dwarf primary. Published B model near the stellar boundary.',
     'w08':'Two L dwarfs. Use component IDs and 2MASS positions. The UCDC discovery-name ID for B is inconsistent.',
     'w09':'Check the parallax difference and excess on B.',
     'w10':'White dwarf primary. Published B model near the stellar boundary.',
     'w12':'B catalogue orbit. Test an unresolved pair before a satellite.',
     'w13':'A has spectroscopic and astrometric motion. Unreliable B flag.',
     'w14':'No probable A crossmatch. Marginal DR3 match checked by position. A jerk for perspective only.',
     'w15':'Unreliable B flag.','w16':'UCDC and UCS spectral types differ.',
     'w17':'Subdwarf and possible white dwarf. Do not rely on a field mass conversion.',
     'w18':'Another component is close to A.',
     'w21':'G 255-34 B with catalogue orbit. A hosts the eccentric planet Gaia-3 b.',
     'w22':'Large differential proper motion. Bound status and photocentre require checking.',
     'w24':'Conditional youth mass. Treat physical association with caution.',
     'w29':'Conditional youth mass near deuterium limit.',
     'w30':'All A visits flagged. Treat only as blending sensitivity.',
     'w32':'Another component is close to A.',
     'w33':'A has large RUWE. UCS and UCDC spectral types differ.',
     'w34':'Young hierarchical system. A has elevated RUWE.'}
    for v in w:
        k=v['key'];i,j=[v[x+'_id']for x in 'ab'];p,q=ga[i],ga[j]
        a,b=[mapped[x]['dr3_source_id']for x in (i,j)];z,t=u.get(a,{}),u.get(b,{})
        r=use_alt.get(k,ss.get(b,{}))
        if t:
            assert t['sys_num']==z['sys_num']
            assert any(v[f] and v[f]==t[g] for f,g in [('spt_ir','sptnir'),('spt_opt','sptopt')]) or k in ('w31','w33')
        if not t:assert r
        sep=delta(p['ra'],p['dec'],q['ra'],q['dec'])
        assert abs(sep-float(v['sep']))<.035
        def back(x):
            y=float(x['ref_epoch'])-2000.
            return [float(x['ra'])-y*float(x['pmra'])/3.6e6/np.cos(np.deg2rad(float(x['dec']))),float(x['dec'])-y*float(x['pmdec'])/3.6e6]
        x=delta(*back(q),r['ra_j2000_formula'],r['dec_j2000_formula']) if r else ''
        xa=delta(*back(p),r['ra_j2000_formula'],r['dec_j2000_formula']) if r else ''
        if r:assert x<xa and x<3.,(k,x,xa)
        if k=='w03':assert x<.5 and xa>19 and float(mass[k]['mass_evo'])==float(v['B_mj'])
        if k=='w08':
            assert t['discovery_name'].endswith('2422622761971220864') and mapped[j]['original_ext_source_id']=='01385969+8110084'
        if k=='w14':
            # Input UCDC DR3 position at epoch 2016.0 propagated to DR4 epoch.
            dt=float(p['ref_epoch'])-2016.
            dr=float(z['ra'])+dt*float(z['pmra'])/3.6e6/np.cos(np.deg2rad(float(z['dec'])))
            dd=float(z['dec'])+dt*float(z['pmdec'])/3.6e6
            err=delta(dr,dd,p['ra'],p['dec'])
            print('w14 residual in mas',err*1000.)
            assert err<.03
            assert abs(float(p['pmra'])-float(z['pmra']))<8. and abs(float(p['pmdec'])-float(z['pmdec']))<8.
        typ='AP XP conditional';ma=xp.get(i,{}).get('mass_gspphot')
        if k in ('w06','w10','w17','w22'):ma=float(z['mass']);typ='UCDC'
        if k=='w21':ma=.705;typ='Fitzmaurice et al.'
        if k in ('w08','w28','w30'):ma={'w08':.08,'w28':.55,'w30':.15}[k];typ='fiducial'
        assert ma,k
        mb=float(v['B_mj']);bt=v['basis']
        if k in ('w06','w10'):mb=J*float(t['mass']);bt='UCDC model'
        if k=='w01':mb=15.;bt='young scale, conditional'
        if k=='w21':mb=.076*J;bt='Gomes et al. single-object scale'
        if k=='w02':mb*=2.;bt='two times single scale, BC'
        pm=np.array([float(q[h])-float(p[h])for h in ['pmra','pmdec']])
        pl=float(p['parallax']);proj=1000.*sep/pl
        dv=np.linalg.norm(pm)*4.74047/pl;ve=42.1219*math.sqrt((float(ma)+mb/J)/proj)
        tag=('nss' if any(y['key']==k for y in given) else '')
        if k in ('w01','w02','w14','w18','w30','w32','w33','w34'):tag+='-jerk'
        if k=='w30':tag+='-all'
        stars.append(dict(key=k,name=v['name'],a_id=i,b_id=j,sep=sep,case=k+'-deltaPi'+('-'+tag.strip('-') if tag else ''),
           a_dr3=a,b_dr3=b,probable_A=mapped[i]['probable_match'],a_2mass=mapped[i]['original_ext_source_id'],
           b_2mass=mapped[j]['original_ext_source_id'],label_A='HIP 66074' if k=='w21' else v['A_label_input'],
           ucdc_system=t.get('sys_num',''),UCDC=t.get('short_name',''),UCS=r.get('name',''),
           offset_B_J2000=x,offset_A_J2000=xa,spt_opt=v['spt_opt'],spt_ir=v['spt_ir'],ucdc_opt=t.get('sptopt',''),
           ucdc_ir=t.get('sptnir',''),ucs_opt=r.get('spt_opt',''),ucs_ir=r.get('spt_ir',''),
           ruwe_A=p['ruwe'],ruwe_B=q['ruwe'],unreliable_B=q['unreliable_astrometry'],plx_A=pl,plx_B=q['parallax'],
           dp_sig=(pl-float(q['parallax']))/np.hypot(float(q['parallax_error']),float(p['parallax_error'])),
           projected_au=proj,pm_speed_kms=dv,escape_at_proj_kms=ve,speed_ratio=dv/ve,
           fiducial_A_solar=float(ma),fiducial_B_jupiter=mb,scale_A=typ,scale_B=bt,alert=alerts.get(k,''),
           ref=v['ref'] or 'https://doi.org/10.1093/mnras/stae2005'))
    save(P/'targets.csv',stars)
    # The IRSA/2MASS crossmatch is keyed on DR3 identifiers.
    import re
    q=(S/'extended'/'data'/'cooling_match.adql').read_text().strip()
    q,n=re.subn(r'\([0-9,]{100,}\)','('+','.join(z['b_dr3']for z in stars)+')',q)
    assert n==1
    (D/'infrared.adql').write_text(q+'\n')
    path=S.parent/'companion-data'/'results'/'gaia_transits.csv'
    rr=[]
    for z in rd(path):
        k=key.get(z['source_id'])
        if not k:continue
        assert k.endswith('a')
        rr.append(dict(key=k[:-1],**z))
    save(I/'stellar_rv.csv',rr)
    save(I/'images.csv',[],['key','use'])
    logs=[]
    for x in [path,*[O/(q+'.csv') for q in ('ucdc','ucs_main','ucs_fundamentalproperties')],*sorted(D.glob('*.csv'))]:
        logs.append(dict(file=str(x.relative_to(S.parent)),sha256=sha(x),bytes=x.stat().st_size))
    save(P/'catalog_files.csv',logs)
    print(len(stars),'pairs',len(rr),'RVS',len(set(z['key'] for z in rr)),'with velocities')
if __name__=='__main__':lookup()
