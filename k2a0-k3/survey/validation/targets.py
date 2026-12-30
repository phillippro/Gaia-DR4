"""Make an observing and archive triage table. Run from this directory."""
from pathlib import Path
import numpy as np,csv
from collections import Counter
here=Path(__file__).resolve().parent
def table(p):
 with p.open() as f:return list(csv.DictReader(f))
z=table(here.parent/'output/all_systems.csv')
flags={r['source_id']:int(r['has_epoch_rvs']) for r in table(here/'coverage.csv')}
action={
 '1310908754150989824':'Test 41.37 d in C after fitting the 24 d and outer orbits. Inject faint lines before new H-band visits.',
 '2907602738096182784':'Fit a luminous subsystem to spectra and astrometry. Compare 23.94 d with 12.10 d and scan-angle effects.',
 '6423735473686817664':'Measure drift in the double-lined binary systemic velocity after removing 14.986 d and modelling 648 d. Compare curvature with a closed orbit.',
 '2053347177588115584':'Refit the known 66.789 d orbit. Simulate a single short period at the actual times before testing 67.052 d.'}
out=[]
for r in z:
 sid=r['source_id']
 if r['flag']!='True' and sid!='1310908754150989824':continue
 field=flags[sid]
 tasks=[]
 if r['near_harmonic']=='True' or r['nss_nearby']=='True' or r['annual']=='True':tasks.append('Test overlap with other solutions, harmonics and sampling aliases')
 if r['boundary']=='True':tasks.append('Profile active bounds and check physical plausibility')
 if r['extra_pass']!='True':tasks.append('Check scan-angle and gate dependence')
 if r['pred_pass']!='True':tasks.append('Repeat period selection inside training folds and predict withheld time blocks')
 tasks.append('Check line profiles for a second velocity system' if field==3 else 'Calibrate combined multi-epoch line sensitivity' if field==2 else 'Use external spectra for a velocity test')
 out.append(dict(source_id=sid,category='41 d dedicated target' if not r['flag']=='True' else 'additional flag' if r['new_screen']=='True' else 'previous flag',
  G=r['phot_g_mean_mag'],ra=r['ra'],dec=r['dec'],catalog_P1_d=r['P1'],catalog_P2_d=r['P2'],screen_P3_d=r['bestP'],has_epoch_rvs=field,quality=['none','very weak','weak','moderate to strong'][field],
  selected_single_rvs=r['nrv'],paired_rvs=r['sb2_n'],delta_BIC=r['bic'],noise_screen=r['family_pass'],first_test=action.get(sid,'. '.join(tasks)+'.')))
assert {r['source_id'] for r in out}==set(flags) and len(out)==48
out.sort(key=lambda r:(r['source_id'] not in action,-r['has_epoch_rvs'],-float(r['delta_BIC'])))
with (here/'validation_targets.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
print(Counter(r['quality'] for r in out),Counter(r['quality'] for r in out if r['category']=='additional flag'))
d=here.parents[1]/'field-test'
grid=np.load(d/'work/six/data.npz')['grid']
sol=[]
for r in table(d/'results/chosen.csv'):
 if r['k']!='22' or r['mode']!='field':continue
 a=np.load(d/'results/fits'/r['filename'])
 x=a['x'];m=x[:4].copy();m[3]=np.exp(m[3])
 mags=np.array([np.interp(m,grid[:,0],c) for c in grid[:,2:].T]);mags[:,1:3]+=x[4:6]
 flux=10**(-.4*mags)*np.minimum(1,m/.079)**6
 fg,fh=(flux/flux.sum(1)[:,None])[[1,4]]
 assert np.allclose(fg,a['fg'])
 P,e,M,i,w,O=x[-6:]
 axis=(sum(m[2:])*(P/365.2569)**2)**(1/3)
 K=2*np.pi*149597870.7/86400/P*axis*np.sin(i)/np.sqrt(1-e*e)
 sol.append(dict(fit=r['filename'],held_out_fold=r['fold'],optimizer_status=r['status'],period_d=P,osculating_e=e,H_fraction_C=fh[2],H_fraction_D=fh[3],osculating_C_K_kms=K*m[3]/sum(m[2:])))
assert len(sol)==6
with (here/'predictions_41d.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,sol[0].keys());w.writeheader();w.writerows(sol)
print(min(r['osculating_C_K_kms'] for r in sol),max(r['osculating_C_K_kms'] for r in sol))
