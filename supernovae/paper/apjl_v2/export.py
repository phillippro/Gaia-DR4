"""Refresh Letter inputs from the parent analysis, including the GaiaXPy filter projections."""
from pathlib import Path
import sys
import shutil
import json
import numpy as np
import pandas as pd
import yaml
import gaiaxpy

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
DATA = HERE / 'data'
DATA.mkdir(exist_ok=True)
sys.path.insert(0, str(PROJECT / 'scripts'))
from paper1_models import physical_grid, GRID
from paper1_bands import BINS
from paper1_xp import base_ids, projected_host, EARLY, POST, CONTROL
from paper1_response import RESPONSE
from scipy.linalg import block_diag

assert gaiaxpy.__version__ == '3.0.0'
for name in ['early_data','early_host','early_fits','onset_profile','xp_bins','xp_continuum',
             'xp_fits','xp_profile','xp_pixels','xp_sensitivity','xp_colour_test','injections','host_validation']:
    shutil.copyfile(PROJECT / 'output' / (name+'.csv'), DATA / (name+'.csv'))
shutil.copyfile(PROJECT/'output/xp_bin_covariance.npz',DATA/'xp_bin_covariance.npz')
sources = json.loads((PROJECT/'data/ground/sources.json').read_text())
sources = {k:v for k,v in sources.items() if '6408878249799922304' in k or 'dong' in k or 'calibration' in k}
(DATA/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
phot = pd.read_csv(PROJECT/'data/gaia_dr4_sn_v3_transits.csv')
phot = phot[(phot.target_name=='ASASSN-15lh') & (phot.g_mjd<57210)]
phot[['source_id','transit_id','g_mjd','g_flux','g_flux_error','g_mag','g_n_obs',
      'phot_g_corr_exf','phot_g_corr_ipd']].to_csv(DATA/'g_epoch.csv',index=False)
with np.load(BINS) as b:
    grid = physical_grid(b)
# Each row is a 1e-19 W m^-2 nm^-1 top hat. Use linear, unstandardized responses.
out = pd.DataFrame({'lo_nm':grid['edges'][:-1],'hi_nm':grid['edges'][1:]})
with np.load(GRID) as g:
    planck = physical_grid(g)
    templates = dict(temperatures=g['temp'])
for system, band in [('GaiaGaia','G'), ('Jkc','V')]:
    path = Path(gaiaxpy.__file__).parent / 'config/filters/dr4' / f'{system}.gaiaxpy_dr4.yaml'
    cfg = yaml.safe_load(path.read_text())['config']
    j = cfg['bands']['values'].index(band)
    assert cfg['fluxBias'][j] == 0
    out[band] = 0.
    templates[band] = np.zeros_like(planck['temp'])
    for arm in ['bp','rp']:
        basis = cfg['XpSampling'][arm+'SampledBases']
        assert cfg['XpMerge'][arm+'Weights'][j] == 1.
        row = np.array(basis['values']).reshape(-1,basis['dimension'])[j]
        out[band] += grid[arm] @ row
        templates[band] += planck[arm][0] @ row
    out[band+'_zp'] = cfg['zeropoints'][j]
out.to_csv(DATA/'filter_projection.csv',index=False)
print(out)
# Preserve only projected matrices, not the PhotPipe library.
arrays = templates
with np.load(RESPONSE) as raw:
    ids = base_ids(raw)
    for name,tid in [('early',EARLY),('post',POST),('control',CONTROL)]:
        pair = [projected_host(raw,b,ids,tid) for b in ('bp','rp')]
        arrays[name+'_design'] = np.vstack([p[1] @ grid[b].T for p,b in zip(pair,['bp','rp'])])
        arrays[name+'_planck'] = np.hstack([planck[b][0] @ p[1].T for p,b in zip(pair,['bp','rp'])])
        arrays[name+'_cov'] = block_diag(*[p[2] for p in pair])
np.savez_compressed(DATA/'samples.npz',**arrays)

from astropy.io.votable import parse_single_table
from hashlib import sha256
xml = PROJECT / 'intermediate/xp'
ccd_path = xml/'6408878249799922304_ccd.xml'
ccd = parse_single_table(ccd_path).to_table()
sources['xp/'+ccd_path.name] = {
    "url": sources["xp/6408878249799922304_phot.xml"]["url"].replace(
        'EPOCH_PHOTOMETRY&','EPOCH_PHOTOMETRY_CCD&'),
    "sha256":sha256(ccd_path.read_bytes()).hexdigest()}
(DATA/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
p = parse_single_table(xml/'6408878249799922304_phot.xml').to_table()
x = parse_single_table(xml/'6408878249799922304.xml').to_table()
assert set(ccd['transit_id'])==set(p['transit_id'])==set(x['transit_id'])
assert len(ccd)==len(p)==len(x)==123
assert (ccd['source_id']==6408878249799922304).all()
def early_row(tab):
    z = tab[tab['transit_id']==EARLY]
    assert len(z)==1
    return z[0]
af=early_row(ccd)
fields = ['af_obs_time','af_flux','af_flux_error']
points = pd.DataFrame({k:af[k].filled(np.nan) for k in fields})
points['af_obs_time'] += 55197
points.index += 1
points.to_csv(DATA/'early_ccd.csv',index_label='af_index')
flags = {'photometry':['transit_acq_flags','transit_proc_flags','phot_ccd_proc_flags','xp_ccd_info_flags'],
         'spectrum':['bp_ccd_info_flags','rp_ccd_info_flags','bp_ccd_proc_flags','rp_ccd_proc_flags']}
f = {n:{k:early_row(tab)[k].tolist() for k in flags[n]} for n,tab in [('photometry',p),('spectrum',x)]}
(DATA/'early_flags.json').write_text(json.dumps(f,indent=2)+'\n')

# Host and background sensitivity of the six-bin result itself.
sensitivity = []
with np.load(RESPONSE) as raw:
    cases = [('nominal',.06,ids,1.),('weak',.02,ids,1.),('strong',.15,ids,1.),
             ('double_offset',.06,ids,2.)]
    cases.extend((f'omit_{j}',.06,[i for i in ids if i != j],1.) for j in ids)
    for label,rc,subids,boost in cases:
        pairs = [projected_host(raw,b,subids,EARLY,rc) for b in ('bp','rp')]
        a = np.vstack([pair[1] @ grid[b].T for pair,b in zip(pairs,('bp','rp'))])
        cov = block_diag(*[p[2]+(boost**2-1)*p[0].sky_sigma.iloc[0]**2 for p in pairs])
        y = np.concatenate([p[0].difference.to_numpy() for p in pairs])
        L = np.linalg.cholesky(cov)
        d = np.linalg.solve(L,a)
        z = np.linalg.solve(L,y)
        f = np.linalg.lstsq(d,z,rcond=None)[0]
        c = np.linalg.inv(d.T @ d)
        row = dict(case=label,cutoff=rc,n=len(subids),chi2=np.sum((z-d@f)**2),
                   contrast=(f[1]-f[4])/10,contrast_se=np.sqrt(c[1,1]+c[4,4]-2*c[1,4])/10)
        for system in ['G','V']:
            w = out[system].to_numpy()
            row[system] = out[system+'_zp'].iloc[0]-2.5*np.log10(w@f)
            row[system+'_se'] = (2.5/np.log(10))*np.sqrt(w@c@w)/(w@f)
        sensitivity.append(row)
checks = pd.DataFrame(sensitivity)
checks.to_csv(DATA/'host_sensitivity.csv',index=False)
print(checks.iloc[:4].round(4).to_string(index=False))
print(checks.iloc[4:].select_dtypes('number').agg(['min','max']).round(4).to_string())
