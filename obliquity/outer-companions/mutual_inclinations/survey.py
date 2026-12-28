"""Gaia astrometric candidates, missing obliquities, and a survey design simulation."""
from common import *
from ranks import lorho
from scipy.stats import norm
def audit():
    p=by(Path('../epoch_study/raw/nea.csv'),'pl_name')
    a=[];get=meta()
    for d in read(C/'candidate_matches.csv'):
        if not d['candidate_id'].startswith('Gaia-ASOI-'):continue
        h=d['host'];t=get(h)
        assert t['source_id']==d['source_id']
        i=float(d['inclination_deg'])
        a.append(dict(host=h,inner=t['inner'],id=d['candidate_id'],solution=d['solution'],in_i=t['in_i'],
              out_i=i,out_err=float(d['inclination_err_deg']),period_days=float(d['period_d']),
              lambda_deg=t['lambda_deg'],nominal_minimum_deg=amin(t['in_i'],i)))
    assert len(a)==2
    write('gaia_asoi.csv',a)
    missing=[]
    for f in read(C/'published_joint_fits.csv'):
        if f['obliquity_in_screen']=='1':continue
        s=p[f['host']+' b']
        missing.append(dict(host=s['hostname'],inner=s['pl_name'],outer=f['outer'],mass_Mj=float(f['M_Mj']),
           mass_hi=float(f['M_Mj_plus']),mass_lo=float(f['M_Mj_minus']),
           min_tilt=float(f['min_tilt_deg']),tilt_hi=float(f['min_tilt_deg_plus']),tilt_lo=float(f['min_tilt_deg_minus']),
           G=float(s['sy_gaiamag']),teff=float(s['st_teff']),a_Rstar=float(s['pl_ratdor']),period=float(s['pl_orbper']),
           note='No match in the frozen obliquity screen'))
    missing.sort(key=lambda r:(r['mass_Mj']>=13,-r['min_tilt']))
    assert len(missing)==7
    write('missing_angles.csv',missing)
def design():
    # Idealized power of the observable statistic. The obliquity fractions are
    # fixed by design, not an occurrence estimate. Directional poles around an
    # edge-on inner orbit drawn from a Fisher law, projected to D_min.
    rng=np.random.default_rng(8522)
    out=[]
    for n in [9,16,30,50,75,100,150,200]:
        count=12000
        # Calibrate permutation null using exchangeable continuous, independent ranks.
        z=np.concatenate([lorho(rng.random((2000,n)),rng.random((2000,n))) for _ in range(8)])
        threshold=float(np.quantile(abs(z),.95,method='higher'))
        for lo,hi in ((12,12),(12,24),(12,36)):
            scores=[];actual=[]
            for _ in range(count//1000):
                # Give one third of systems a large projected angle.
                lam=rng.uniform(0,30,(1000,n))
                lam[:,:n//3]=rng.uniform(30,150,(1000,n//3))
                width=np.where(lam>30.,hi,lo)
                k=np.deg2rad(width)**-2
                u=rng.random((1000,n))
                c=1+np.log(u+(1-u)*np.exp(-2*k))/k
                si=np.sqrt(1-c*c)
                x=si*np.cos(rng.uniform(0,2*np.pi,(1000,n)))
                proxy=np.abs(np.rad2deg(np.arcsin(x))+rng.normal(0,7,(1000,n)))
                wl=abs(wrap(lam+rng.normal(0,10,(1000,n))))
                scores.append(lorho(wl,proxy))
                actual.append(lorho(lam,np.arccos(abs(c))))
            s=np.hstack(scores)
            out.append(dict(n=n,large_obliquity_count=n//3,sigma_small_deg=lo,sigma_large_deg=hi,
             tilt_noise_deg=7,projected_angle_noise_deg=10,simulations=count,permutation_critical=threshold,
             average_ideal_rho=float(np.mean(np.hstack(actual))),average_observed_rho=float(s.mean()),
             rejection_fraction=float(np.mean(abs(s)>threshold))))
        print(n,[round(q['rejection_fraction'],3) for q in out[-3:]],flush=True)
    write('design_simulation.csv',out)
if __name__=='__main__':audit();design()
