"""How much do the angular terms add to the B orbit in the matched RV models?

Use the evidences, not the medians of individual evidence ratios, to
marginalize the stellar planet choice and covariance family. Compare with
the separate no-B-velocity refits, where a new search is required.
"""
from cd_holdout import *
def run():
    out=[]
    for v in ['pub','seg90','raw','rawseg90','segBT','rawsegBT','rawsegSpline','segSpline']:
        allrows=stack('spectral/skyfit_'+v+'_*_grouped_*_*_0.csv')
        records={(r['law'],int(r['model']),int(r['rep'])):r for r in allrows}
        if not records:continue
        for pp in [laws,laws[1:6],['annual','annualGP','earth'],*[[k] for k in laws],['astro']]:
            nums={k:[r for r in range(4) if all((k,j,r) in records for j in range(4))] for k in pp}
            if min(map(len,nums.values()))<2:continue
            g=[records[k,j,r] for k in pp for j in (2,3) for r in nums[k]]
            def compute(idx):
                def Z(isB,turn=None):
                    ln=[]
                    for k in pp:
                        reps=nums[k] if idx is None else [idx]
                        for j in range(2*isB,2*isB+2):
                            h=[records[k,j,r] for r in reps]
                            a=floats(h,'logz')
                            if turn:a=[q+float(r[turn]) for r,q in zip(h,a)]
                            ln.append(lse(a)-log(len(a)))
                    return lse(ln)-log(len(ln))
                z=Z(0);tot=Z(1)
                ns,ni,off=[Z(1,key) for key in ['off_scan','off_image','off_sky']]
                angular=tot-off
                gaia=.5*(tot-ns+ni-off)
                return dict(ln_full=tot-z,ln_no_sky_term=off-z,ln_sky=angular,ln_Gaia=gaia,
                            ln_images=angular-gaia,conditional_Gaia=tot-ns,conditional_images=tot-ni,
                            sky_factor=exp(angular),full_factor=exp(tot-z))
            b=compute(None);m=[compute(r) for r in sorted(set.intersection(*map(set,nums.values())))]
            join(b,m,'ln_sky ln_Gaia ln_images ln_full',[min,max],['min','max'])
            key='+'.join(pp)
            if pp==laws:
                a,=[r for r in read('results/cd_average.csv') if r['data']==v and r['controls']==key and float(r['priorA'])==.5]
                assert abs(float(a['lnB'])-b['ln_full'])<1.e-6
            e=min(min(floats(g,t+'_ess')) for t in ('off_scan','off_image','off_sky'))
            p=max(max(floats(g,t+'_peak')) for t in ('off_scan','off_image','off_sky'))
            out.append(dict(data=v,controls=key,n=len(pp),repeats=len(m),min_ess=e,max_weight=p,**b))
    summary('cd_angular',out)
if __name__=='__main__':run()
