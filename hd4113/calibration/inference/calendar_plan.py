"""Final review calendar and independent position forecasts for a later epoch.

The file paths are local. No proposal, observatory configuration or calendar
event is created. Use UTC in the exported table and the preceding evening in
Chile to identify an observing night. The legacy grid is centered on Sep 29.
"""
import argparse
import csv
import json
import numpy as np
from scipy.linalg import helmert
from predictions import OUTPUT, PAPER, read, q, table, en, rho, pa, barycentric, take, orbit
from plan import risk, periastron
from visibility import visit_names
from design_checks import forecasts

OBS = PAPER/'observing'


def load(s):
    return json.loads((OUTPUT/(s+'.json')).read_text())


def dump(name,d):
    (OBS/(name+'.json')).write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')


def predict_j2000(d, t):
    p=en(d,t)
    # Convert au/yr to km/s. The sign is positive for relative recession.
    r=barycentric(d,t)
    np.testing.assert_allclose((r[:,:,2,:2]-r[:,:,0,:2])[:,:,::-1]*d['parallax'][:,None,None],
                               p,rtol=0,atol=1.e-6)
    velocity=(r[:,:,2,5]-r[:,:,0,5])*4.740470463533348
    return p,velocity


def discriminate(x,y,err,seed=832):
    """Out-of-batch discrimination under equal *design* probabilities.

    For each model use a Gaussian discriminant with covariance estimated
    on three batches. Evaluate on actual non-Gaussian held-out forecasts
    perturbed by independent, isotropic measurement errors. The two fits
    may share physical inputs. This is not a posterior model probability.
    """
    rng=np.random.default_rng(seed)
    matrix=np.zeros((2,2),int)
    for i in range(4):
        sets=[x,y]
        parts=[np.arange(len(m))//(len(m)//4)==i for m in sets]
        train=[a[~keep] for a,keep in zip(sets,parts)]
        means=[a.mean(0) for a in train]
        covs=[np.cov(a.T)+np.eye(2)*err**2 for a in train]
        def score(a,k):
            c=covs[k]
            b=a-means[k]
            return np.einsum('ij,jk,ik->i',b,np.linalg.inv(c),b)+np.linalg.slogdet(c)[1]
        for j,(a,keep) in enumerate(zip(sets,parts)):
            pos=a[keep]+err*rng.normal(size=a[keep].shape)
            idx=(score(pos,1)<score(pos,0)).astype(int)
            matrix[j]+=np.bincount(idx,minlength=2)
    return dict(counts=matrix.tolist(),balanced_accuracy=np.mean(np.diag(matrix)/matrix.sum(1)))


def astrometry(case='extended'):
    dates=[a for a in csv.DictReader((OUTPUT/'visibility.csv').open()) if a['site']=='Paranal']
    time=np.array([float(r['BJD_TDB']) for r in dates])
    d=read(case)
    pos,velocity=predict_j2000(d,time)
    scenarios={n:en(read(case+'_'+n),time) for n in ['old','nosp','nohip']}
    forecasts=[]
    rows=[]
    for k,datetime in enumerate(dates):
        x=pos[:,k]
        label=datetime['UT_date']
        item=dict(ut=label, position={}, contrast={}, rv={})
        for sig in [.1,.2,.5,1.0,3.0]:
            item['position'][sig]=risk(x,np.eye(2)*sig**2,d)
        for sig in [.05,.1,.2,.5]:
            item['rv'][sig]=risk(velocity[:,k,None],np.eye(1)*sig**2,d)
        for name,samples in scenarios.items():
            y=samples[:,k]
            delta=np.median(y,0)-np.median(x,0)
            item['contrast'][name]=dict(en=q(y),delta_mas=delta.tolist(),norm_mas=np.linalg.norm(delta),
                decision={sig:discriminate(x,y,sig) for sig in [.1,.2,.5,1.]})
        row=dict(datetime)
        for name,col in [('east_mas',x[:,0]),('north_mas',x[:,1]),('rho_mas',rho(x)),('PA_deg',pa(x)),
                         ('RV_C_minus_A_kms',velocity[:,k])]:
            for p,v in zip(['p025','p16','median','p84','p975'],q(col)):row[name+'_'+p]=round(v,5)
        row['east_north_r']=round(np.corrcoef(x.T)[0,1],5)
        row['literature_shift_mas']=round(item['contrast']['old']['norm_mas'],4)
        rows.append(row)
        forecasts.append(item)
        print(label,row['rho_mas_median'],row['PA_deg_median'],row['literature_shift_mas'],
              round(item['contrast']['old']['decision'][.2]['balanced_accuracy'],3),flush=True)
    table(OBS/'gravity.csv',rows)
    dump('gravity_scenarios',forecasts)


def bracketing(case='extended',n=1600):
    designs=load(case+'_design_checks')
    current=load(case+'_derived')
    plan=load(case+'_plan')
    nights=list(csv.DictReader((OUTPUT/(case+'_visits.csv')).open()))
    days=[r['UT_date'] for r in nights]
    T=np.array([float(r['BJD_TDB']) for r in nights])
    d=read(case)
    X=orbit(d,'b',T)[1]+orbit(d,'C',T)[1]+d['offset_PFS_post'][:,None]
    var=d['J_PFS2']**2+plan['rms_formal']**2
    tp=periastron(d)
    train=d['chain']//6<2
    # The minimax choice has already used the first 12 chains. The rows
    # below evaluate mean and worst linear timing risk on the other 12 only.
    def score(idx,red):
        x=X[~train][:,idx]
        t=T[idx]
        y=tp[~train]
        H=helmert(len(t))
        c=np.cov(x.T)+np.eye(len(t))*var[~train].mean()+red**2*np.exp(-np.abs(t[:,None]-t)/5)
        v=np.cov(np.c_[x,y].T)[:-1,-1]
        z=H@v
        return 24.*np.sqrt(np.var(y,ddof=1)-z@np.linalg.solve(H@c@H.T,z))
    loss=[]
    for name,c in designs['campaigns'].items():
        idx=[days.index(day) for day in c['dates']]
        assert c['dates']==visit_names(c['offsets'])
        for omitted in [None]+idx:
            use=[i for i in idx if i!=omitted]
            loss.append(dict(program=name,omitted_UT=days[omitted] if omitted is not None else 'none',
                independent_rms_h=round(score(use,0.),4),correlated_rms_h=round(score(use,2.),4)))
    table(OBS/'missed_night.csv',loss)
    # Additional direct validation for the weather-tolerant program. Simulate
    # a missing night and infer conditional distributions using disjoint batches.
    result={}
    favored=designs['campaigns']['singleloss4']['dates']
    other=designs['campaigns']['four']['dates']
    idx=[days.index(day) for day in favored]
    assert len(favored)==4
    for omitted in idx:
        mask=[i for i in idx if i!=omitted]
        s=forecasts(X[:,mask],tp[:,None],var,T[mask],d['chain'],n,4077,2.)
        result[days[omitted]]=s
        print('loss',days[omitted],s['root_mean_posterior_variance'][0]*24,flush=True)
        dump('loss_simulations',result)
    rows=[]
    for i,(r,date) in enumerate(zip(nights,days)):
        row={k:v for k,v in r.items() if k not in ['core4','extended6','extended8','backup4','offset_d']
             and not k.startswith('delta_from_Sep29')}
        row.update(priority_4=int(date in favored),paired_4=int(date in other),
                   BJD_minus_Tp_d=round(T[i]-current['intervals']['T2027_BJD_TDB'][2],5))
        for p,v in zip(['p025','p16','median','p84','p975'],q(X[:,i]-X[:,idx[0]])):
            row['delta_from_Sep26_mps_'+p]=round(v,4)
        assert abs(np.median(X[:,i])-float(r['model_PFS_mps_p50']))<.000051
        rows.append(row)
    assert favored[0]=='2027-09-26'
    table(OBS/'pfs.csv',rows)
    report=[]
    for name,c in designs['campaigns'].items():
        r=c['normal']
        a=c['correlated']
        worst=max(row['correlated_rms_h'] for row in loss if row['program']==name)
        report.append(dict(program=name, dates=' '.join(c['dates']), n_visit=len(c['dates']),
                    expected_sd_h=round(24*r['root_mean_posterior_variance'][0],4),
                    expected_red_sd_h=round(24*a['root_mean_posterior_variance'][0],4),
                    recovered_red_rms_h=round(24*a['rms_realized_error'][0],4),
                    coverage_red=a['timing_coverage68'],worst_loss_linear_h=worst,
                    mass_b_sd_Mj=round(a['root_mean_posterior_variance'][3],5),
                    mass_C_sd_Mj=round(a['root_mean_posterior_variance'][4],5),
                    mutual_sd_deg=round(a['root_mean_posterior_variance'][-1],5)))
    table(OBS/'rv_designs.csv',report)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('mode',choices=['rv','sky'])
    cli.add_argument('--n',type=int,default=1600)
    a=cli.parse_args()
    OBS.mkdir(parents=True,exist_ok=True)
    if a.mode=='rv':
        bracketing(n=a.n)
    else:
        astrometry()
