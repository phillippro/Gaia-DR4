"""Conditional check of earlier screen waveforms in independent observations. Run from validation/ground."""
from positions import *
import gzip,json
epoch=2451545+17.5*365.25
def table(file,field):
    data=Path('raw/'+file+'.tsv').read_text().splitlines()
    i=next(i for i,s in enumerate(data) if s.startswith('recno\t') and field in s.split('\t'))
    h=data[i].split('\t')
    rows=[]
    for row in data[i+3:]:
        if not row.strip() or row.startswith('#'):break
        rows.append(dict(zip(h,[t.strip() for t in row.split('\t')])))
    return rows
def load_models():
    models={}
    for i in range(2):
        out='../../output/'
        data=json.load(gzip.open(out+f'results{i}.json.gz'))['stars']
        for prefix in ['retry','final']:
            for k,g in json.load(gzip.open(out+f'{prefix}{i}.json.gz')).items():
                if 'al' in g:data[k]['al']=g['al']
        for k,g in data.items():
            if k in stars:models[k]=g['al']
    for t in targets:
        assert abs(models[t['source_id']]['elements'][2][0]-float(t['screen_P3_d']))<0.001
    return models
def xy(t,el,rv=False):
    P,e,ph=el
    M=2*np.pi*((t/P+ph+.5)%1-.5)
    E=M+0.85*e*np.sign(np.sin(M))
    for i in range(24):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1e-8
    x=np.cos(E)
    y=np.sqrt(1-e*e)*np.sin(E)
    if rv:return np.c_[(1-e*e)*x,y]/(1-e*x)[:,None]
    return np.c_[x-e,y]
def catalogue(k):
    a=next(a for a in read('../../input/sample.csv') if a['source_id']==k)
    return [(float(a['period'+s]),float(a['eccentricity'+s]),-float(a['t_periastron'+s])/float(a['period'+s])) for s in ('','2')]
def offsets(group):
    return np.column_stack([np.array(group)==g for g in sorted(set(group))]).astype(float)
def linear(y,s,X):
    A=X/s[:,None]
    b=y/s
    pars,_,rank,_=np.linalg.lstsq(A,b,rcond=1e-11)
    assert rank==X.shape[1]
    r=y-X@pars
    h=(A*np.linalg.pinv(A).T).sum(1)
    return dict(chi2=np.sum((r/s)**2),wrms=np.sqrt(np.average(r**2,weights=1/s**2)),loo=np.sqrt(np.mean((r/(1-h))**2)),beta=pars)
def check(k,trial,jd,y,s,labels,base,el3):
    x=jd-epoch
    D=np.column_stack([offsets(labels)]+[xy(x,el,True) for el in base])
    rows=[]
    a=linear(y,s,D)
    for label,el in [('screen',el3),('circular',[el3[0],0,0])]:
        Z=np.c_[D,xy(x,el,True)]
        b=linear(y,s,Z)
        cov=np.linalg.inv((Z/s[:,None]).T@(Z/s[:,None]))[-2:,-2:]
        # Maximal radius of the joint 95% ellipse about its best fit. Conditional on fixed ephemerides, quoted independent errors.
        limit=np.linalg.norm(b['beta'][-2:])+np.sqrt(5.991465*np.linalg.eigvalsh(cov)[-1])
        rows.append(dict(source_id=k,baseline=trial,signal=label,P3_d=el[0],n=len(jd),span_days=np.ptp(jd),base_parameters=D.shape[1],dof_added_model=len(jd)-D.shape[1]-2,chi2_base=a['chi2'],chi2_with=b['chi2'],gain_chi2=a['chi2']-b['chi2'],delta_BIC_known_errors=a['chi2']-b['chi2']-2*np.log(len(x)),wrms0_kms=a['wrms'],wrms1_kms=b['wrms'],loo_rms0_kms=a['loo'],loo_rms1_kms=b['loo'],K_kms=np.linalg.norm(b['beta'][-2:]),conditional_joint95_K_envelope_kms=limit))
    return rows
def hip_checks(models):
    out=[]
    for a in read('results/hipparcos.csv'):
        k=a['source_id']
        r=np.loadtxt('raw/'+a['file'])
        r=r[r[:,6]>0]
        t=(r[:,1]-26.25)*365.25
        d=r[:,3:5]
        H=np.c_[d,r[:,2],d*r[:,1,None]]
        def design(el):
            return (xy(t,el)[:,:,None]*d[:,None,:]).reshape(len(t),4)
        el=models[k]['elements'][-1]
        coeff=np.array(models[k]['coeff'][-1])
        assert abs(np.linalg.norm(coeff.reshape(2,2),2)-models[k]['amp'])<1e-6
        sig=design(el)@coeff
        X=np.column_stack([H]+[design(o) for o in catalogue(k)])
        # Hypothetical sensitivity only. Do not fit raw residuals for special IAD solutions.
        sma,smb=np.linalg.svd(coeff.reshape(2,2),compute_uv=False)
        K=2*np.pi*149597870.7/(86400*el[0])*sma/models[k]['plx_fit']*np.sqrt((1-(smb/sma)**2)/(1-el[1]**2))
        snr=[]
        for Z in (H,X):
            snr.append(np.sqrt(linear(sig,r[:,6],Z)['chi2']))
        out.append(dict(source_id=k,hip=a['hip'],K_if_dark_primary_kms=round(K,3),screen_signal_to_noise_after_5p=round(snr[0],3),screen_signal_to_noise_after_5p_and_catalogue=round(snr[1],3),solution_type=a['solution_type']))
    write('results/hip_sensitivity.csv',out)
if __name__=='__main__':
    models=load_models()
    hip_checks(models)
    tok='3797206978968367616'
    gj='1515952176488267008'
    data=[]
    for a in table('tok','O-C'):
        data.append(dict(source_id=tok,series='J/AJ/163/161/table4',instrument='RVM' if 'R' in a['Inst'] else 'CHIRON',JD=2400000+float(a['Date']),rv_kms=a['RVel'],error_kms=a['e_RVel'],published_OC=a['O-C']))
    for a in table('gjobs','Inst'):
        data.append(dict(source_id=gj,series='J/A+A/626/A31/table2',instrument=a['Inst'],JD=2400000+float(a['JD']),rv_kms=a['RV'],error_kms=a['e_RV'],published_OC=''))
    assert len(data)==35
    write('results/literature_epochs.csv',data)
    results=[]
    for k in [tok,gj]:
        d=[a for a in data if a['source_id']==k]
        jd,y,s=[np.array([float(a[h]) for a in d]) for h in ('JD','rv_kms','error_kms')]
        labels=[a['instrument'] for a in d]
        el=models[k]['elements'][2]
        if k==tok:
            pub=[(float(o['Per']),float(o['e']),(epoch-2400000-float(o['T']))/float(o['Per'])) for o in table('tok','Per')]
            assert len(pub)==2
            results+=check(k,'Tokovinin two orbits',jd,y,s,labels,pub,el)
            # Published residuals are conditional on their two-orbit fit. Give offsets to each instrument.
            results+=check(k,'Published O-C + offsets',jd,np.array([float(a['published_OC']) for a in d]),s,labels,[],el)
        else:
            results+=check(k,'Gaia catalogue two orbits',jd,y,s,labels,catalogue(k),el)
            results+=check(k,'Gaia screen first two orbits',jd,y,s,labels,models[k]['elements'][:2],el)
    write('results/rv_tests.csv',results)
    for a in results:print(a['baseline'],a['signal'],*[round(a[b],4) for b in ('delta_BIC_known_errors','wrms0_kms','wrms1_kms','loo_rms0_kms','loo_rms1_kms','K_kms')])
