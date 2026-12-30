"""Offline consistency tests of inputs, timing, power and operational files."""
from common import *
import numpy as np
import gzip
from datetime import datetime as DT
from scipy.stats import norm
from cd import validate
def near(x,y,tol):assert abs(float(x)-float(y))<tol,(x,y,tol)
def check():
    validate()
    metadata=read(I/'sources.csv')
    for q in metadata:
        src=D.parent/q['parent']
        if src.is_file():assert sig(src)==q['sha256'],q
    for name,n in [('archiveCD',406),('archiveHD',458),('published_positions',17),('published',23),('ids',34)]:
        assert len(read(I/(name+'.csv')))==n,(name,n)
    hist=[r for r in read(I/'Hband.csv') if r['date']!='2024-10-21']
    assert len(hist)==22 and sum(r['published']=='True'for r in hist)==21
    assert sum(r['role']=='future'for r in read(I/'historic_dates.csv'))==6
    assert len(read(O/'etc.csv'))==39
    for case in read(I/'etc_receipts.csv'):
        typ=case['tag']
        data=gzip.decompress((I/('ETC_'+typ+'.json.gz')).read_bytes())
        assert hashlib.sha256(data).hexdigest()==case['returned']
        obj=json.loads(data);assert obj['success']
        req=json.loads((I/('request_'+typ+'.json')).read_text())
        for k in ('sky','target','seeing','instrument','timesnr'):assert req[k]==obj['input'][k]
        assert req['timesnr']=={'DET1.DIT':300,'DET1.NDIT':1}
        near(req['sky']['airmass'],1.5,.0001)
    for k,z in [('H',15.96),('K',18.13)]:
        q=[r for r in read(O/'etc.csv')if r['band']==k and r['median_1nm']]
        assert len(q)==1
        near(q[0]['median_1nm'],z,.01)
    windows=read(O/'windows.csv')
    assert len(windows)>850
    lookup={(q['target'],q['mid_utc']):q for q in windows}
    assert len(lookup)==len(windows)
    for key,total in [('CD',3507.2),('HD',3560)]:
        r=[p for p in read(O/'time.csv')if p['target']==key]
        near(sum(float(q['seconds'])for q in r[:-1]),total,.001)
        near(r[-1]['seconds'],total,.001)
        assert total<3600
    for f in ('cd_visits','hd_visits'):
        r=read(O/(f+'.csv'))
        assert len(r)==(24 if f=='cd_visits'else 16)
        for v in r:
            base=lookup[(v['target'],v['mid_utc'])]
            assert all(v[k]==s for k,s in base.items())
            assert float(v['max_airmass'])<=1.50 and float(v['min_moon_sep_deg'])>=30 and float(v['max_sun_deg'])<=-18.
            assert v['window_start']<=v['mid_utc'][:10]<=v['window_end']
            assert (DT.fromisoformat(v['end_utc'])-DT.fromisoformat(v['start_utc'])).total_seconds()==3600
            if v['target']=='HD':
                assert v['mid_utc'][:10] in v['valid_mid_dates'].split() and len(v['valid_mid_dates'].split())==int(v['n_screened'])
                assert np.hypot(float(v['B_east']),float(v['B_north']))>200
                rad=np.hypot(float(v['c_fibre_e']),float(v['c_fibre_n']))
                near(rad,max(float(v['c_sep']),80.),.02)
        if f=='hd_visits':assert sum(float(v['c_sep'])<80. for v in r)==3
    z=[p for p in read(O/'cd_visits.csv')if p['plan']=='late']
    assert len(z)==8
    x=np.array([float(p['g'])for p in z]);leverage=np.linalg.norm(x-x.mean())
    near(leverage,1.9396,.0002)
    near(float(z[7]['nominal_ms'])-float(z[2]['nominal_ms']),627,1.)
    assert abs(float(z[7]['BERV_kms'])-float(z[4]['BERV_kms']))<.1
    near(norm.cdf(222*leverage/100.-norm.ppf(.99)),.97612,.0001)
    d=read(O/'cd_scatter.csv')
    for err,z in [(100,.83308),(150,.46320)]:
        near(only(d,plan='late',model='constant',sigma=err,K=222)['p_estimated'],z,.0001)
    phase=read(O/'cd_phase.csv')
    for v in phase:
        if float(v['K_ms'])==0:near(v['bank_power'],.01,.002)
    p=read(O/'hd_power.csv')
    m=read(O/'hd_mocks.csv')
    for v in m:
        if v['truth'] in ['0','A']:near(v['Bc_p'],.01,.003)
        if v['truth']!='B' or v['orbit']!='base'or float(v['shared_rho'])!=0:continue
        for test in ['BA','Bc']:
            r=only(p,sampling=v['plan'],orbit=v['orientation'],trend='quad',series=test,sigma_B=v['sigma_B'],sigma_c=v['sigma_c'] if test=='Bc'else 0)
            near(v[test+'_p'],r['p04'],.011)
    for f in ('HD_sequence','CD_sequence'):
        q=read(D/'forms'/(f+'.csv'))
        assert len(q)==(240 if f.startswith('HD')else 16)
        groups=set((v.get('plan'),v['visit'])for v in q)
        for a,b in groups:
            rows=[v for v in q if v.get('plan')==a and v['visit']==b]
            near(sum(float(r['nominal_charge_s'])for r in rows),2760 if a else 2907.2,.01)
            if a:
                assert ''.join(v['OBSSEQ']for v in rows)=='OSOOOSOSDOOOSOS'
                assert rows[7]['DIT_s']==rows[8]['DIT_s']=='1' and rows[8]['NDIT']=='84'
                for lab in ['B','c']:
                    assert sum(int(v['NDIT'])*int(v['DIT_s'])for v in rows if v['aim']==lab and v['OBSSEQ']=='O')==720
    print('PASS. Reference spectra, schedules, exposure budgets, analytic power and Monte Carlo checks.')
if __name__=='__main__':check()
