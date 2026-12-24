"""Frozen-design forecasts for an independent position and an RV sequence.
Noise is added analytically in a linear risk, with testing on disjoint chains.
No predicted datum is used for posterior inference.
"""
from itertools import combinations
from datetime import date, timedelta
import argparse,json,csv
import numpy as np
from scipy.linalg import helmert
from astropy.time import Time
from predictions import read, q, OUTPUT, en, pa, rho, orbit, barycentric, take, table, stats, jd
from visibility import visit_names, OFFSETS
NAMES=['T2027_d','P_b_d','e_b','m_b_Mj','i_b_deg','i_C_deg','m_C_Mj','P_C_yr','mutual_deg','e_C']
def periastron(d):return d['Tp_b']+20*d['P_b']
def target(d):return np.column_stack([periastron(d)]+[d[k] for k in ('P_b','e_b','m_b','i_b','i_C','m_C','P_C','mutual','e_C')])
def iso(t):return np.asarray(Time(t,format='jd',scale='tdb',precision=0).isot).tolist()

def risk(X,N,d,free=False):
    """Prediction RMS for held-out chains, averaging heteroscedastic noise exactly.
    X is n x p. N is constant p x p or n individual scalar variances."""
    y=target(d);v=np.asarray(N)
    if free:
        H=helmert(X.shape[1])
        X=X@H.T
        if v.ndim==2:v=H@v@H.T
    scores=[]
    scores_base=[]
    for i in range(4):
        test=d['chain']%4==i
        def cov(mask):return np.eye(X.shape[1])*np.mean(v[mask]) if v.ndim==1 else v
        xc=X-X[~test].mean(0);yc=y-y[~test].mean(0)
        A=xc[~test];B=yc[~test]
        W=np.linalg.solve(A.T@A+len(A)*cov(~test),A.T@B)
        scores.append(((yc[test]-xc[test]@W)**2).mean(0)+np.diag(W.T@cov(test)@W))
        scores_base.append((yc[test]**2).mean(0))
    rms=lambda a:dict(zip(NAMES,np.sqrt(np.mean(a,axis=0))))
    return dict(now=rms(scores_base),new=rms(scores))

def select4(X,y,noise,offset):
    """Enumerate practical short programs. Use only even-chain training data."""
    xs=X-X.mean(0);ys=y-y.mean()
    V=xs.T@xs/len(xs)+np.eye(X.shape[1])*noise.mean()
    v=xs.T@ys/len(xs);var=np.mean(ys**2)
    rows=[]
    H=helmert(4)
    for ix in combinations(range(len(offset)),4):
        d=offset[list(ix)]
        if d[0]<-7 or d[-1]>7 or d[0]>-3 or d[-1]<3:continue
        # Permit nights on either side of the passage and locations near it.
        if np.sum(abs(d)<=2)<1 or np.sum(d<=-1)<1 or np.sum(d>=1)<1:continue
        w=H@v[list(ix)]
        rows.append((np.sqrt(var-w@np.linalg.solve(H@V[np.ix_(ix,ix)]@H.T,w)),d))
    return min(rows,key=lambda row:row[0])[1]

def sky(d,comparison=False,case='joint'):
    dates=['2025-09-11','2027-07-15','2027-08-15','2027-09-15','2027-11-15','2028-09-15','2030-09-15']
    tt=np.array([jd(day+'T05:00:00') for day in dates])
    x=en(d,tt);s=barycentric(d,tt)
    v=(s[:,:,2,5]-s[:,:,0,5])*4.740470463533348
    row={}
    if comparison:
        h=en(read(case+'_nohip' if case!='main' else 'nohip'),tt)
        k=en(read(case+'_nosp' if case!='main' else 'nosp2'),tt)
    for j,date in enumerate(dates):
        p=x[:,j];r=dict(en=q(p),rho=q(rho(p)),pa=q(pa(p)),r=np.corrcoef(p.T)[0,1],v=q(v[:,j]))
        if date!='2025-09-11':
            r['position']={str(noise):risk(p,np.eye(2)*noise**2,d) for noise in [.10,.20,.50,1.,3.]}
        if date in ['2025-09-11','2027-09-15']:
            r['velocity']={str(noise):risk(v[:,j,None],np.eye(1)*noise**2,d) for noise in [.05,.10,.20,.50]}
        if comparison:
            a=h[:,j];b=k[:,j]
            delta=b.mean(0)-a.mean(0)
            r['omit_hip_vs_omit_sphere']=dict(norm_mas=np.linalg.norm(np.median(b,axis=0)-np.median(a,axis=0)),
                pa_nohip=q(pa(a)),pa_nosphere=q(pa(b)),en_nohip=q(a),en_nosphere=q(b),
                difference_to_combined_spread=float(np.sqrt(delta@np.linalg.solve(np.cov(b.T)+np.cov(a.T),delta))))
        row[date]=r
    return row

def run(case,full=False):
    d=read(case)
    visibility=[r for r in csv.DictReader((OUTPUT/'visibility.csv').open()) if r['site']=='LCO']
    delta=np.arange(-13,14)
    assert [r['UT_date'] for r in visibility]==visit_names(delta)
    t=np.array([float(r['BJD_TDB']) for r in visibility])
    rv=orbit(d,'b',t)[1]+orbit(d,'C',t)[1]
    sub=slice(None,None,72)
    np.testing.assert_allclose(rv[sub],barycentric(take(d,sub),t)[:,:,0,5]*4740.470463533348,atol=1.e-6,rtol=0)
    x=rv+d['offset_PFS_post'][:,None]
    formal=json.loads((OUTPUT/'rv_audit.json').read_text())['median_sigma']
    var=formal**2+d['J_PFS2']**2
    point=periastron(d)
    assert abs(np.median(point)-t[13])<5
    train=(d['chain']%2)==0
    core=select4(x[train],point[train],var[train],delta)
    designs={'eight':OFFSETS,'six':[-6,-3,-1,1,3,6],'four':list(map(int,core)),'symmetric4':[-4,-1,1,4],
             'requested4':[-3,0,6,7],'extended6':[-6,-3,0,2,6,7],
             'extended8':[-12,-6,-3,0,2,6,7,12],
             'dense5':[-2,-1,0,1,2],'one_week':list(range(-3,4))}
    out=dict(quantiles=[.025,.16,.5,.84,.975],periastron=iso(q(point)),periastron_BJD_TDB=q(point),
        rms_formal=formal,jitter=q(d['J_PFS2']),model_sigma=np.sqrt(np.mean(var)),campaigns={})
    for name,days in designs.items():
        idx=np.where(np.isin(delta,days))[0]
        v=x[:,idx]
        ta=t[idx];N=np.eye(len(ta))*var.mean()+4*np.exp(-np.abs(ta[:,None]-ta)/5)
        out['campaigns'][name]=dict(offsets=days,dates=visit_names(days),tied=risk(v,var,d),free=risk(v,var,d,True),
             red_free=risk(v,N,d,True),free_4mps=risk(v,np.eye(len(ta))*16.,d,True))
        if name in ('requested4','extended6','extended8','symmetric4'):
            # Forecast loss of any one visit. This is deliberately separate
            # from the nominal complete-program calculation.
            omit={}
            for m,day in enumerate(visit_names(days)):
                omit[day]=risk(np.delete(v,m,axis=1),var,d,True)['new']['T2027_d']
            out['campaigns'][name]['drop_one_d']=omit
    for i,r in enumerate(visibility):
        r['offset_d']=int(delta[i]);r['core4']=int(delta[i] in designs['requested4'])
        r['extended6']=int(delta[i] in designs['extended6']);r['extended8']=int(delta[i] in designs['extended8'])
        r['backup4']=int(delta[i] in designs['symmetric4'])
        for label,v in [('model_PFS_mps',x[:,i]),('delta_from_Sep29_mps',x[:,i]-x[:,13])]:
            for k,val in zip(['025','16','50','84','975'],q(v)):r[label+'_p'+k]=round(float(val),4)
    table(OUTPUT/(case+'_visits.csv'),visibility)
    if full:out['sky']=sky(d,True,case)
    (OUTPUT/(case+'_plan.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('Tp',case,out['periastron'],'sigma',out['model_sigma'])
    print('now',out['campaigns']['eight']['tied']['now'])
    for name,r in out['campaigns'].items():
        print(name,r['offsets'],[round(r[k]['new']['T2027_d'],3) for k in ('tied','free','red_free','free_4mps')])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',default='main')
    p.add_argument('--full',action='store_true')
    run(**vars(p.parse_args()))
