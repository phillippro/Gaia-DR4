"""Check the independently calibrated RV and activity period scans.
Test published SOPHIE nights against Keck determinations of a candidate.
The two Keck reductions share the same spectra. They do not constitute
independent predictions of each other.
"""
from robust_summary import *
import numpy as np
from wide_profile_view import unique
sys.path.insert(0,str(D/'extended'))
import velocity_scan as vs
def sweep():
    a=stack('extended/rvscan_v2/peak_*.csv')
    d=stack('extended/rvscan_v2/drop_*.csv')
    q=unique(a,'key case band')
    assert len(a)==sum(1+len(vs.bands[k]) for k,l in vs.cases)
    assert all(int(x['trials'])==8192 for x in a)
    assert len({x['seed'] for x in a})==len(vs.cases)
    status=[];changes=[]
    for g,t in sorted(group(d,'key case band mode').items()):
        v=q[g[:3]];c=dict(key=g[0],case=g[1],band=g[2],mode=g[3],n=len(t),P=v['P'],K=v['K'],frac=v['frac'])
        k0=float(v['K']);p0=2*np.pi*float(v['phase'])
        for y in t:
            arg=2*np.pi*float(y['phase'])
            y['dv']=abs(k0*np.exp(1j*p0)-float(y['K'])*np.exp(1j*arg))
            y['phase_diff']=((arg-p0)/(2.*np.pi)+.5)%1.-.5
        join(c,t,'K frac dv gain phase_diff')
        j=max(t,key=lambda z:z['dv'])
        c.update(worst_by_vector=j['dropped'],worst_mean_jd=j['day'],worst_count=j['n'])
        changes.append(c)
    for (k,l),t in group(a,'key case').items():
        obs=next(x for x in t if x['band']=='best')
        assert int(obs['grid_rank'])==1
        for r in t:
            assert float(r['normal'])>=float(obs['normal']) and float(r['sign30'])>=float(obs['sign30'])
        status.append(obs)
    assert len(status)==43
    summary('activity_periods',a);summary('activity_overall',status)
    summary('activity_changes',changes)
    selected=[]
    for (key,case,band),t in group(d,'key case band').items():
        if key=='g239' and (band=='best' or (case in ('HIRES','CLS','delta','HIRES-activity','HIRES-quadratic') and band in ('b0','b1'))):
            for g,u in group(t,'mode').items():
                selected+=sorted(u,key=lambda v:-v['dv'])[:4]
    summary('activity_influence',selected)
    return q
def contrast(model,P,degree=1):
    # Flat offsets and optional common low-order trend. Freeze null
    # weights using the same fixed convention as the periodogram.
    t,y,e,c,p,cols,eq=vs.series('g239',model)
    w,_=vs.weights(y,e,c,p,eq,cols)
    b=vs.T*(t-2455300.)/P
    X=np.c_[np.cos(b),np.sin(b)]
    H=vs.null_space((p*w[:,None]).T).T*w
    assert np.max(abs(H@p))<1.e-8
    B=H@X;d=H@y
    cov=np.linalg.inv(B.T@B);v=cov@(B.T@d)
    x=vs.single(t,y,w,p,1./P)
    assert abs(np.linalg.norm(v)-x['K'])<1.e-6
    return v,cov,d,B
def predict(q):
    records=[]
    for origin in ['HIRES','CLS','HIRES-activity','HIRES-quadratic']:
        for band in ['b1','b0']:
            r=q['g239',origin,band];P=float(r['P'])
            coef,C,d0,M0=contrast(origin,P)
            for out in ['SOPHIE','SOPHIE-late','SOPHIE-all']:
                v,V,d,M=contrast(out,P)
                y=d-M@coef;Z=np.eye(len(y))+M@C@M.T
                ep0=.5*(d@d-y@y)
                ep1=.5*(d@d-y@np.linalg.solve(Z,y)-np.linalg.slogdet(Z)[1])
                diff=coef-v;chi=diff@np.linalg.solve(C+V,diff)
                q0=M@coef
                records.append(dict(source=origin,trial=band,period=P,predict=out,N=len(d),
                    c=coef[0],s=coef[1],K=np.linalg.norm(coef),k_test=np.linalg.norm(v),
                    cos_phase=coef@v/(np.linalg.norm(coef)*np.linalg.norm(v)),
                    phase_delta=np.angle(complex(*v)/complex(*coef))/(2*np.pi),
                    fixed_log_pred=ep0,propagated_log_pred=ep1,discrepancy_2d=chi,
                    factor=(q0@d)/(q0@q0),factor_sigma=(q0@q0)**-.5,
                    test_gain=d@d-np.sum((d-M@v)**2),fit_gain=d0@d0-np.sum((d0-M0@coef)**2)))
    summary('activity_predictions',records)
    for u in records:
        if u['trial']=='b1' and u['predict']!='SOPHIE-all':
            print(u['source'],u['predict'],*(round(u[k],3)for k in 'period K k_test cos_phase propagated_log_pred factor factor_sigma'.split()))
if __name__=='__main__':predict(sweep())
