"""After unblinding: retrieve the SB ephemeris and do a separate conditional astrometric test.
Score the fixed SB templates on AL positions, allowing for a scan-angle dependent shift.
Small template library is only a descriptive comparison, not a false alarm probability.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import csv,json
import numpy as np
from pathlib import Path
D=Path(__file__).resolve().parent
def read(f):
    return {r['source_id']:r for r in csv.DictReader(open(f))}
def test(d,sid,templates):
    e=d['epochs']
    t,psi,pf,err,y=map(lambda k:np.asarray(e[k],float),['t_ast_yr','psi','plx_factor','ast_err','ast_obs'])
    err=err*float(d['summary']['k']);W=1/err; Y=y*W
    s,c=np.sin(psi),np.cos(psi)
    Z=np.stack([s,c,pf,t*s,t*c,np.sin(3*psi),np.cos(3*psi),np.sin(5*psi),np.cos(5*psi)],axis=1)*W[:,None]
    T=np.array([[float(z[k]) for k in ['period','eccentricity','t_periastron']] for z in templates.values()])
    P,ec,Tp=T.T
    m=((t[:,None]*365.25-Tp)*2*np.pi/P)%(2*np.pi)
    lo=np.zeros_like(m);hi=np.ones_like(m)*2*np.pi
    for _ in range(50):
        u=(lo+hi)/2
        left=u-ec*np.sin(u)<m
        lo=np.where(left,u,lo);hi=np.where(left,hi,u)
    X=np.cos(u)-ec;H=np.sin(u)*np.sqrt(1-ec**2)
    A=np.stack([s*W,c*W],1)
    B=np.concatenate([A[None]*q.T[:,:,None] for q in [X,H]],axis=2)
    zi=np.linalg.qr(Z,mode='reduced')[0]
    bz=B-zi@(zi.T@B)
    qb=np.linalg.qr(bz,mode='reduced')[0]
    gain=np.sum((qb.transpose(0,2,1)@Y)**2,axis=1)
    i=list(templates).index(sid)
    Xorb=np.column_stack([Z,B[i]])
    groups=np.r_[0,np.cumsum(np.diff(t)*365.25>4)]
    def cv(X):
        # Explicit reduced-rank guard also prevents using a saturated leave-group model.
        q=0
        for k in np.unique(groups):
            h=groups==k
            a,_,rank,_=np.linalg.lstsq(X[~h],Y[~h],rcond=None)
            if rank<len(a):return np.nan
            q+=np.sum((Y[h]-X[h]@a)**2)
        return q
    v0,v1=cv(Z),cv(Xorb)
    return dict(n=len(t),groups=len(np.unique(groups)),sb1_days=P[i],delta_chi2=gain[i],
                rank=1+int((gain>gain[i]).sum()),n_templates=len(gain),cv_chi2_angle=v0,cv_chi2_orbit_angle=v1,
                conditional_R2=1-v1/v0,delta_BIC=gain[i]-4*np.log(len(y)))
def main():
    obs=json.load(open(D.parent/'newtest/SB20.json'));tem=read(D.parent/'newtest/cache/K.csv')
    blinded=read(D/'unblinded.csv')
    rows=[dict(**r,**test(obs[s],s,tem)) for s,r in blinded.items()]
    rows.sort(key=lambda d:-d['conditional_R2'])
    for row in rows:
        row['priority']=int(int(row['accepted']) and float(row['adopt_frac'])<.05 and row['rank']==1 and row['conditional_R2']>0)
    with open(D/'conditional_validation.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    z={'checked':len(rows),'predicted_better':sum(int(r['conditional_R2']>0) for r in rows),
       'rank1_positive':sum(int(r['rank']==1 and r['conditional_R2']>0) for r in rows),'priority':sum(r['priority'] for r in rows)}
    (D/'conditional.json').write_text(json.dumps(z,indent=2))
    print(z)
if __name__=='__main__':main()
