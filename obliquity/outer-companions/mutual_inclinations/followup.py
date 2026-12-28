"""Planning sensitivity for four missing spin measurements. No new detections."""
from common import *
from geometry import curve,all_giants,surfaces,summarize,LOW,HIGH
from itertools import product
def main():
    a=np.linspace(LOW,HIGH,136);b=np.linspace(-5,5,201)
    p=[t for t in build_joint() if t['planetary']]
    missing=[t for t in read(R/'missing_angles.csv') if float(t['mass_Mj'])<13]
    more={r['host']:r for r in all_giants() if r['host'] in {t['host'] for t in missing}}
    assert set(more)=={'WASP-34','WASP-67','WASP-132','HATS-59'}
    current=sum(surfaces(r,curve(r),a,b) for r in p)
    checks=summarize(current,a,b,1.,'current',p)
    obs=by(R/'population.csv','model')['planets']
    assert abs(checks['BF_slope_over_null']-float(obs['BF_slope_over_null']))<1.e-9
    fits={}
    for h,v in more.items():
        c=curve(v)
        for l in [5,75]:
            r=dict(v,lambda_deg=l,abs_lambda=l,lambda_hi=10,lambda_lo=10)
            fits[(h,l)]=surfaces(r,c,a,b)
    rows=[]
    names=['WASP-34','WASP-67','HATS-59','WASP-132']
    for k in [0,1,2,4]:
        tests=[(names[:k],s)for s in product([5,75],repeat=k)]
        if k==1:tests=[([h],s)for s in product([5,75],repeat=1) for h in names]
        for hosts,angles in tests:
            x=current+sum(fits[z] for z in zip(hosts,angles))
            t=summarize(x,a,b,1.,'conditional',p+hosts)
            q=dict(scenario='hypothetical' if k else 'baseline',n_total=len(p)+k,assumed_error=10 if k else '',
                   **{h+'_lambda':dict(zip(hosts,angles)).get(h,'') for h in names},
                   **{key:t[key] for key in ['Pr_broader','BF_slope_over_null','slope_median','slope_lo95','slope_hi95']})
            rows.append(q)
            if k<4 or angles in [(75,75,5,5),(5,5,5,5)]:
                print(hosts,angles,round(q['Pr_broader'],3),round(q['BF_slope_over_null'],3),flush=True)
    write('followup_scenarios.csv',rows)
if __name__=='__main__':main()
