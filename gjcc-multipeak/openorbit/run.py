"""Blind, paired OpenOrbit v2.4 run on pre-merged simulated AL transits.
Run from any directory: python -B run.py --m 8
Use --resume only to append additional prescribed slots or missing templates.
"""
import os,sys,hashlib,json,csv,argparse,time
from pathlib import Path
import multiprocessing as mp,concurrent.futures as cf
ROOT=Path(__file__).resolve().parent
for env in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[env]='1'
os.environ['MPLCONFIGDIR']=str(ROOT/'.mpl')
sys.dont_write_bytecode=True
sys.path[:0]=[str(ROOT.parent.parent/'refits/lib'),str(ROOT.parent/'benchmark')]
import numpy as np
import gaiamock,gaiamock.dr4 as dr4
from draws import make
if gaiamock.__version__ != '1.1.0':
    raise RuntimeError('This benchmark uses gaiamock==1.1.0')
OUT='''source_id trial kind slot period ecc snr y_sha256 cpu_s wall_s reason'''.split()
FIT='''status error in_catalog first_pass rule_A rule_B triage_pass n_epochs visibility_periods
chi2_5_dof triage_chi2_dof template_used template_z k k_origin parallax_5p_mas sigma_parallax_5p_mas p_min_days
period_days sigma_period_days eccentricity sigma_eccentricity a0_mas sigma_a0_mas a0_over_error
parallax_fitted_mas sigma_parallax_mas parallax_over_error parallax_corrected_mas
reduced_chi2_orbit chi2_orbit chi2_5 chi2_6 F2_gaiamock_binned ruwe5_gaiamock_binned
search_boundary uncertainty_valid n_clipped clipped_epochs gap runner_up_period
scan_angle_delta_bic scan_angle_delta_bic_h3 scan_angle_status scan_angle_error
M_G_fit mass_function_msun long_period_flag lp_error phi_peri_rad sigma_phi_peri_rad
A_mas sigma_A_mas B_mas sigma_B_mas F_mas sigma_F_mas G_mas sigma_G_mas
inclination_deg sigma_inclination_deg t_periastron_days sigma_t_periastron_days'''.split()

def why(r):
    if r['in_catalog']:return 'passed'
    if r['status']!='orbital':return r['status']
    if not r['triage_pass']:return 'below_triage'
    cuts=[]
    if not r['uncertainty_valid']:cuts.append('covariance')
    if r['search_boundary']:cuts.append('boundary')
    if not r['a0_over_error']>5:cuts.append('a0')
    if not r['parallax_over_error']>5:cuts.append('parallax')
    if not r['reduced_chi2_orbit']<2:cuts.append('gof')
    if not cuts and not r['first_pass']:cuts.append('extension')
    if r['first_pass'] and not r['rule_A']:cuts.append('rule_A')
    if r['first_pass'] and r['rule_A'] and not r['M_G_fit']<22:cuts.append('abs_mag')
    return '+'.join(cuts) or 'unclassified'

def solve(d,y):
    ep=d['epochs'];g=d['metadata']
    def val(k):
        return float(g[k]) if g.get(k) is not None else np.nan
    c=time.process_time();w=time.perf_counter()
    # Pass no injection parameters, target label, or spectroscopic information.
    r=dr4.fit_catalog_solution(ep['t_ast_yr'],ep['psi'],ep['plx_factor'],y,ep['ast_err'],
         val('phot_g_mean_mag'),val('bp_rp'),val('tentative_parallax_bias'),
         source_id=int(g['source_id']),transit_id=ep['transit_id'],
         ipd_frac_multi_peak=val('ipd_frac_multi_peak'),run_jackknife=False)
    row={'cpu_s':time.process_time()-c,'wall_s':time.perf_counter()-w,'reason':why(r)}
    for k in FIT:
        x=r.get(k)
        row[k]=int(x) if isinstance(x,(bool,np.bool_)) else x
    if not np.isclose(r['k'],d['summary']['k'],rtol=1e-6,atol=0):
        raise ValueError('Unexpected error scale')
    return row

def solve_template(args):
    sid,d,m,done=args
    z=make(d)
    Y=z['Y'];kind=np.asarray(z['kind'])
    assert Y.shape==(len(kind),len(d['epochs']['ast_err']))
    assert np.isfinite(Y).all() and Y.dtype==np.float64 and Y.flags.c_contiguous
    by=[np.flatnonzero(kind==k) for k in range(4)]
    assert all(len(ids)>=m for ids in by)
    result=[]
    for slot in range(m):
        for k in range(4):
            i=by[k][slot];key=(sid,k,slot)
            h=hashlib.sha256(Y[i].astype('<f8',copy=False).tobytes()).hexdigest()
            if key in done:
                old=done[key]
                if old['y_sha256']!=h or int(old['trial'])!=i:
                    raise ValueError('Trial changed on resume: '+str(key))
                continue
            row=dict(source_id=sid,trial=i,kind=k,slot=slot,y_sha256=h)
            row.update({a:z[a][i] for a in ('period','ecc','snr')})
            row.update(solve(d,Y[i]));result.append(row)
    return sid,result

def run():
    p=argparse.ArgumentParser(__doc__)
    choice=p.add_mutually_exclusive_group(required=True)
    choice.add_argument('--m',type=int,help='first m within each source and kind')
    choice.add_argument('--all',action='store_true',help='all trials for the selected templates')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--out',type=str,default=None)
    p.add_argument('--data',type=Path,default=ROOT.parent/'newtest/SB.json')
    p.add_argument('--select',type=Path,default=ROOT.parent/'benchmark/layout.csv')
    p.add_argument('--first',type=int,default=1,help='one-based row in layout')
    p.add_argument('--last',type=int,default=None,help='one-based row in layout, inclusive')
    args=p.parse_args();path=ROOT/Path(args.out or ('fits_all.csv' if args.all else 'fits.csv')).name
    if args.m is not None and args.m<1: p.error('--m must be positive')
    data=json.loads(args.data.read_text())
    layout=list(csv.DictReader(args.select.open()))[args.first-1:args.last]
    counts={r['source_id']:int(r['n_per_type']) for r in layout}
    select=[r['source_id'] for r in layout]
    assert len(select)==len(set(select))
    done={}
    if args.resume and path.exists():
        with path.open() as f:
            for r in csv.DictReader(f):
                key=(r['source_id'],int(r['kind']),int(r['slot']))
                if key in done:raise ValueError('duplicate trial!')
                done[key]={a:r[a] for a in ('trial','y_sha256')}
    t0=time.perf_counter();n=0
    with path.open('a' if args.resume else 'x',newline='') as out:
        w=csv.DictWriter(out,fieldnames=OUT+FIT)
        if not done:w.writeheader()
        pending=[(sid,data[sid],counts[sid] if args.all else args.m,{k:v for k,v in done.items() if k[0]==sid}) for sid in select]
        cpu=0.
        with cf.ProcessPoolExecutor(args.jobs,mp_context=mp.get_context('fork')) as pool:
            fs=[pool.submit(solve_template,a) for a in pending]
            for future in cf.as_completed(fs):
                sid,rows=future.result()
                w.writerows(rows);out.flush()
                cpu+=sum(r['cpu_s'] for r in rows);n+=len(rows)
                print(sid,n,'CPU %.2fs'%cpu,'wall %.2fs'%(time.perf_counter()-t0),flush=True)
if __name__=='__main__':run()
