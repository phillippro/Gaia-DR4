"""Exploratory forward checks of real-data candidates. No injection labels, no training.
The sample was selected on full data; this diagnostic is not an external confirmation.
"""
from features import E,H,R,ML,obs,array,joblib,np,pd
from orbits import refine
import json
def design(a,period,ecc,phase,clean):
    t,psi,pf,sig,y=a.T;s=np.sin(psi);c=np.cos(psi)
    A=np.column_stack([s,c,t*s,t*c,pf])
    if clean:A=np.column_stack([A,np.cos(3*psi),np.sin(3*psi),np.cos(5*psi),np.sin(5*psi)])
    M=(2*np.pi*365.25*t/period+phase)%(2*np.pi)
    U=np.full(len(t),np.pi)
    for _ in range(16):U-=(U-ecc*np.sin(U)-M)/(1-ecc*np.cos(U))
    X=np.cos(U)-ecc; V=np.sqrt(1-ecc**2)*np.sin(U)
    assert np.max(np.abs(U-ecc*np.sin(U)-M))<1.e-9
    return A/sig[:,None],np.column_stack([A,s*X,c*X,s*V,c*V])/sig[:,None],y/sig
def forward(d,ml):
    a=array(d);t=a[:,0]
    group=np.r_[0,np.cumsum(np.diff(t)*365.25>4)]
    count=int(group.max()+1)
    k=int(np.floor(.80*count));idx=group<k
    detail=dict(n_train=int(idx.sum()),n_out=int((~idx).sum()),visits=count,train_visits=k,train_span_days=float(np.ptp(t[idx])*365.25))
    if idx.sum()<30 or np.ptp(t[idx])<1 or (~idx).sum()<3:return detail
    # The test epochs are absent from the search, peak choice and coefficient fit.
    b=a[idx];feat=ML.feats(b,b[:,4:5]);prob=ml.predict_proba(feat)[0];j=int(prob[3]>prob[2])
    z=refine(b,b[:,4][None,:],feat[:,16:18])
    p,e,phi=(z[k][0,j] for k in ('period','ecc','phase'))
    a0,a1,y=design(a,p,e,phi,j)
    def err(A):
        co,_,rank,_=np.linalg.lstsq(A[idx],y[idx],rcond=None)
        if rank<A.shape[1]:return np.nan
        return ((y[~idx]-A[~idx]@co)**2).sum()
    e0,e1=err(a0),err(a1)
    detail.update(early_peak=j,early_period=p,early_e=e,base_sse=e0,orbit_sse=e1,forward_gain=1-e1/e0 if e0>0 else np.nan,
                  early_boundary=z['boundary'][0,j])
    return detail
def main():
    v=pd.read_csv(H/'observed.csv',dtype={'source_id':'int64','region':'str'},float_precision='round_trip')
    stars=obs(E/'field')
    chosen=v[v.hy_deploy|v.oo.eq(1)].copy().reset_index(drop=True)
    model=joblib.load(R/'mixed/mixed.joblib')
    extra=[]
    for r in chosen.itertuples():
        d=stars[str(r.source_id)];a=array(d)
        f=ML.feats(a,a[:,4:5])
        z=refine(a,a[:,4][None,:],f[:,16:18])
        out=forward(d,model)
        if r.hy_peak<2:
            assert np.isclose(z['period'][0,r.hy_peak],r.hy_period,rtol=1e-10)
            out['local_limit']=bool(z['boundary'][0,r.hy_peak])
        else:out['local_limit']=False
        extra.append(out)
    full=pd.concat([chosen,pd.DataFrame(extra)],axis=1)
    full['tested']=np.isfinite(full.forward_gain)
    full['forward_ok']=full.tested&(full.forward_gain>0)
    full['stable']=full.tested&((full.early_period/full.hy_period-1).abs()<.05)
    full['priority']=full.stable&full.forward_ok&~full.local_limit&full.early_boundary.eq(0)&(full.hy_period<full.train_span_days)
    full['native_period_match']=((full.hy_period/full.oo_period-1).abs()<.05)
    full['long']=full.hy_period>=2000
    full.sort_values(['priority','stable','forward_gain'],ascending=False).to_csv(H/'candidate_review.csv',index=False)
    agg=full.groupby('review').agg(n=('review','size'),tested=('tested','sum'),gain=('forward_ok','sum'),
        stable=('stable','sum'),priority=('priority','sum'),boundary=('local_limit','sum'),
        long=('long','sum'),oo_matching_period=('native_period_match','sum')).reset_index()
    agg.to_csv(H/'observed_checks.csv',index=False)
    print(agg.to_string(index=False))
if __name__=='__main__':main()
