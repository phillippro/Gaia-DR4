"""HD 188164. Fit the common velocity without assuming a template for the inner orbit."""
from joint import *
d=pd.read_csv('raw/sb2.csv').sort_values('obs_time_rv')
assert d.rv_validity_flag_primary.all() and d.rv_validity_flag_secondary.all()
t=d.obs_time_rv.values-2739.375
y=d.radial_velocity_secondary.values
delta=d.radial_velocity_primary.values-y
s=np.hypot(.3,np.hypot(.4*d.radial_velocity_primary_error.values,.6*d.radial_velocity_secondary_error.values))
day=np.floor(t);u=t/365.25
out=[]
def fit(X,ok,rob):
    w=ok/s
    r,b=fitlinear(X,y,w)
    if rob:
        for _ in range(30):
            w=ok/s/np.sqrt(1+((y-X@b)/(.65))**2)
            prev=b;r,b=fitlinear(X,y,w)
            if max(abs(b-prev))<1.e-8:break
    return b
for sel,ok in [('all',t==t),('drop first day',day>day[0]),('split>20',abs(delta)>20),('split>35',abs(delta)>35)]:
 for model in ['catalogue','screen']:
    el=I['long']['cat'][1] if model=='catalogue' else I['long']['model']['elements'][1]
    B=np.c_[np.ones(len(y)),-delta,xy(t,[el],True)]
    for method in ['WLS','robust']:
        rob=method=='robust'
        for kind,Z in [('baseline',B),('slope',np.c_[B,u]),('quadratic',np.c_[B,u,u**2]),('1500d',np.c_[B,xy(t,[I['long']['model']['elements'][2]],True)])]:
            b=fit(Z,ok,rob)
            days=np.unique(day[ok]);jacks=np.array([fit(Z,ok&(day!=q),rob) for q in days])
            er=np.std(jacks,axis=0)*np.sqrt(len(days)-1)
            r=y-Z@b
            pred=np.array([np.mean((y-Z@p)[ok&(day==q)]**2) for q,p in zip(days,jacks)])
            row=dict(selection=sel,timing=model,method=method,extra=kind,N=sum(ok),days=len(days),alpha=b[1],gamma=b[0],K648=np.linalg.norm(b[2:4]),rms=np.sqrt(np.mean(r[ok]**2)),heldout_day_rms=np.sqrt(pred.mean()),heldout_day_median=np.median(pred**.5))
            if kind in ['slope','quadratic']:row.update(slope_kms_yr=b[4],jackknife_se=er[4])
            if kind=='quadratic':row.update(quadratic=b[5],quadratic_se=er[5])
            if kind=='1500d':row.update(K1500=np.linalg.norm(b[4:]))
            out.append(row)
            if sel=='split>20' and model=='catalogue' and rob and kind=='slope':
                pd.DataFrame(dict(t=t,delta=delta,gamma=y+delta*b[1],outer=B[:,2:]@b[2:4],gamma_after_outer=y+delta*b[1]-B[:,2:]@b[2:4],trend=b[0]+u*b[4],used=ok)).to_csv('results/hd188164_gamma.csv',index=False)
pd.DataFrame(out).to_csv('results/binary.csv',index=False)
print(pd.DataFrame(out).query('extra=="slope" and timing=="catalogue"').to_string(index=False))
