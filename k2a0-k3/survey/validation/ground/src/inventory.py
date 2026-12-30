"""Build inventory using the downloaded records. Never treat an archive match as an orbit."""
from positions import *
from collections import defaultdict,Counter
from datetime import date, timedelta
import re
def source(v,x='ra',y='dec',year=2000):
    sep,k=closest(float(v[x]),float(v[y]),year)
    return k,round(sep,3)
def night(jd):
    return str(date(1858,11,17)+timedelta(days=int(float(jd)-2400000.5)))
d3=[a for a in read('raw/dr3.csv') if a['probable_match']=='true']
assert len(d3)==48 and {a['source_id'] for a in d3 if a['source_id']==a['dr3_source_id']}==set(stars)
hip={v['source_id']:v for v in read('results/hipparcos.csv')}
assert {a['hip'] for a in read('raw/hippos.csv')}=={a['hip'] for a in hip.values()}
names={}
sim=[]
for a in read('raw/simbad.csv'):
    k,d=source(a)
    if d<1 and 'Gaia DR3 '+k in a['ids']:
        names[k]=a['main_id']
        sim.append(dict(source_id=k,separation_arcsec=d,**a))
write('results/identifications.csv',sim)
ref={a['oid']:a['source_id'] for a in sim}
vel=[]
for a in read('raw/vel.csv'):
    if a['oidref'] in ref and 'yCat.13' not in a['bibcode']:vel.append(dict(source_id=ref[a['oidref']],**a))
write('results/catalogue_velocities.csv',vel)
names.update({'2907602738096182784':'nu1 Col / HD 37430','1515952176488267008':'GJ 490 A','2053347177588115584':'KIC 5366254','1310908754150989824':'StKM 1-1369','163233981593016064':'V1096 Tau','3313329950449219200':'Melotte 25 VA 593'})
events=[]
def add(k,series,day,ident,rv='',e='',note='',sep='',jd=''):
    events.append(dict(source_id=k,series=series,night=day,record=ident,rv_kms=rv,err_kms=e,remarks=note,sep_arcsec=sep,JD=jd))
from test_orbits import table
gr=table('grenier','HJD')
assert len(gr)==1 and gr[0]['HIP']=='26412'
v=gr[0]
add('2907602738096182784','Grenier99',night(v['HJD']),'J/A+AS/135/503/table7',v['RV'],v['e_RV'],'HJD as published',jd=v['HJD'])
sdss19={(a['obj'],a['mjd']):a for a in read('raw/dr19a.csv')}
rej=[]
for a in read('raw/apogee.csv'):
    k,d=source(a)
    if d>=2:
        rej.append(dict(nearest_source_id=k,sep_arcsec=d,survey='APOGEE DR17',record=a['visit_id']))
        continue
    r=sdss19[a['apogee_id'],a['mjd']]
    assert k==r['gaia_dr3_source_id'] and abs(float(r['v_rad'])-float(a['vhelio']))<0.002
    add(k,'APOGEE17',night(a['jd']),a['visit_id'],a['vhelio'],a['vrelerr'],'STARFLAG '+a['starflag']+' / CCF components '+r['n_components'],d,a['jd'])
for a in read('raw/dr19visit.csv'):
    k,d=source(a,'RA','DEC',2016)
    assert k==sdss19[a['APOGEE_ID'],a['MJD']]['gaia_dr3_source_id'] and d<3
    add(k,'APOGEE19',night(a['JD']),a['APOGEE_ID']+' '+a['MJD'],a['VRAD'],a['VRELERR'],'STARFLAG '+a['STARFLAG']+' / CCF components '+a['N_COMPONENTS'],d,a['JD'])
assert sum(a['series'].startswith('APOGEE') for a in events)==len(sdss19)
for a in read('raw/sdssspec.csv'):
    k,d=source(a,year=2000+(float(a['mjd'])-51544.5)/365.25)
    assert d>4
    rej.append(dict(nearest_source_id=k,sep_arcsec=d,survey='SDSS optical DR17',record=a['plate']+'-'+a['mjd']+'-'+a['fiberID']))
write('results/rejected_sdss.csv',rej)
for a in read('raw/raveobs.csv'):
    k,d=source(a,'ra_input','dec_input')
    assert d<1 and k==a['source_id']
    z=a['rave_obs_id']
    add(k,'RAVE6',z[:4]+'-'+z[4:6]+'-'+z[6:8],z,a['hrv_sparv'],a['hrv_error_sparv'],'SPARV',d)
for a in read('raw/lrscone.csv'):
    k,d=source(a)
    assert d<1
    if k=='2053347177588115584':
        assert a['obsid']=='52903218' and a['planid']=='kepler08B56096_2' and a['spid']=='3' and a['fiberid']=='218'
        v=next(r for r in vel if r['source_id']==k and r['bibcode']=='2016A&A...594A..39F')
        assert 'spec-56096-kepler08B56096_2_sp03-218.fits' in Path('raw/k2targets.tsv').read_text()
        add(k,'LAMOST_LRS',a['obsdate'],a['obsid'],v['velvalue'],v['meanerror'],'Frasca 2016 ROTFIT / same spectrum',d)
    else:
        add(k,'LAMOST_LRS',a['obsdate'],a['obsid'],note='Spectrum only / SNRr '+a['snrr']+' / fibermask '+a['fibermask'],sep=d)
mrs={}
for a in read('raw/mrscone.csv'):
    k,d=source(a)
    assert d<2
    if a['coadd']!='1':continue
    key=(k,a['obsdate'],a['obsid'])
    if key in mrs:assert mrs[key]['rv_br1']==a['rv_br1']
    mrs[key]=a
for (k,day,z),a in mrs.items():
    ok=float(a['rv_br1'] or -9999)>-999 and float(a['rv_br1_err'] or -1)>0 and a['rv_br_flag']=='0' and a['bad_b']=='0' and a['bad_r']=='0'
    add(k,'LAMOST_MRS',day,z,a['rv_br1'] if ok else '',a['rv_br1_err'] if ok else '','Coadd / '+('BR1' if ok else 'no accepted BR1')+' / flag '+a['rv_br_flag'],source(a)[1])
for a in read('results/literature_epochs.csv'):
    add(a['source_id'],'Tokovinin22' if 'J/AJ/' in a['series'] else 'Sperauskas19',night(a['JD']),a['series'],a['rv_kms'],a['error_kms'],a['instrument'],jd=a['JD'])
for a in read('raw/esoprod.csv'):
    k,d=source(a,'s_ra','s_dec',2000+(float(a['t_min'])-51544.5)/365.25)
    assert d<5 and k in ['5088266279769174656','163233981593016064']
    add(k,a['instrument_name'],night(float(a['t_min'])+2400000.5),a['dp_id'],note='Spectrum / '+a['target_name'],sep=d)
for a in read('raw/crihr.csv'):
    if a['dp_cat']=='SCIENCE' and a['dp_tech'].startswith('SPECTRUM'):
        add('6423735473686817664','CRIRES',a['dp_id'][6:16],a['dp_id'],note='Raw / '+a['ob_name'])
assert len([a for a in events if a['series']=='CRIRES'])==43
events.sort(key=lambda a:(a['source_id'],a['night'],a['record']))
write('results/ground_records.csv',events)
special={'6423735473686817664':'SB9 1183 gives the inner orbit and gamma only. Extract both components from two CRIRES nights. Test long drift after 14.986 d and 648 d.',
'2907602738096182784':'One dated 1991 RV. Need new component velocities around the predicted 23.94 d extrema.',
'1310908754150989824':'APOGEE already used. LAMOST LRS SNRr 2.65. Need new C-sensitive infrared spectra over several 41.37 d cycles.',
'2053347177588115584':'One LAMOST night. Published ROTFIT RV is from the same spectrum. Near the known 66.79 d orbit.',
'3797206978968367616':'Known quadruple. Published velocities disfavor adding the 97.25 d waveform to measured star.',
'1515952176488267008':'Known multiple. 107.94 d result is fragile with only 3 remaining degrees of freedom.',
'163233981593016064':'Published SB3 spectra. Re-extract all components to test 10.28 d. No single-star RV fit.',
'3539548180030720384':'Geneva-Copenhagen reports 4 observations as a summary. No dated series recovered.',
'5088266279769174656':'Three X-shooter arms on one night. No new period test.',
'3313329950449219200':'Check component identity and LAMOST fiber offsets before mixing LRS and MRS velocities.',
'4747090226849408896':'SACY and RAVE report different velocities. Recover the SACY epoch and check line blending.'}
out=[]
series=['APOGEE17','APOGEE19','RAVE6','LAMOST_MRS','LAMOST_LRS','Tokovinin22','Sperauskas19','Grenier99','XSHOOTER','UVES','CRIRES']
for a in targets:
    k=a['source_id']
    h=hip.get(k,{})
    e=[v for v in events if v['source_id']==k]
    ns={s:len({v['night'] for v in e if v['series']==s}) for s in series}
    rv_nights=sorted({v['night'] for v in e if v['rv_kms']!=''})
    found=sorted({v['night'] for v in e})
    cat=len([v for v in vel if v['source_id']==k])
    memo=special.get(k,'Sparse or blended data. Verify the measured star.' if rv_nights else 'Spectrum found. RV quality needs checking.' if found else 'Check original references for dates.' if cat else 'No independent ground RV found in searched sources.')
    out.append(dict(source_id=k,name=' '.join(names.get(k,'').split()),hip=h.get('hip',''),hd=h.get('hd',names[k].split()[-1] if names.get(k,'').startswith('HD ') else ''),hip_positive_sigma=h.get('n_positive_sigma',''),screen_P3_days=round(float(a['screen_P3_d']),5),P1_days=round(float(a['catalog_P1_d']),6),P2_days=round(float(a['catalog_P2_d']),6),ground_dates=len(found),dates_with_numeric_rv=len(rv_nights),first_ground_date=found[0] if found else '',last_ground_date=found[-1] if found else '',**ns,MRS_BR1_dates=len({v['night'] for v in e if v['series']=='LAMOST_MRS' and v['rv_kms']!=''}),simbad_non_gaia_entries=cat,assessment=memo))
write('results/inventory.csv',out)
for col in ['ground_dates','dates_with_numeric_rv',*series,'MRS_BR1_dates','simbad_non_gaia_entries']:
    print(col,sum(a[col]>0 for a in out),sum(a[col]>1 for a in out),sum(a[col] for a in out))
print('any ground including catalogue',sum(bool(a['ground_dates'] or a['simbad_non_gaia_entries']) for a in out))
print('any RV or hip',sum(bool(a['ground_dates'] or a['simbad_non_gaia_entries'] or a['hip']) for a in out))
for a in out:
    if a['ground_dates'] or a['simbad_non_gaia_entries'] or a['hip']:print(a['source_id'],a['name'],a['ground_dates'],a['dates_with_numeric_rv'],a['simbad_non_gaia_entries'])
