"""Separate blind re-fit of real DR4 astrometric observations for the 96 preselected SB1s."""
import sys,os,csv,json,math,argparse,time
from pathlib import Path
from collections import Counter
sys.dont_write_bytecode=True
from run import dr4,np,ROOT,FIT,why

def direct_5p(d):
    t,psi,pf,y,err=(np.asarray(d['epochs'][k],float) for k in ('t_ast_yr','psi','plx_factor','ast_obs','ast_err'))
    if len(t)<6:return np.nan
    s,c=np.sin(psi),np.cos(psi)
    X=np.column_stack([s,c,t*s,t*c,pf])/err[:,None]
    beta,_,rank,_=np.linalg.lstsq(X,y/err,rcond=None)
    return float(beta[4]) if rank==5 else np.nan

def real_fit(d):
    ep=d['epochs'];g={k:v if v is not None else np.nan for k,v in d['metadata'].items()}
    # DR4 centroid_pos_al is relative to a fixed reference point. The published
    # reduction preserves parallax and proper motion. Do not add them a second time.
    return dr4.fit_catalog_solution(ep['t_ast_yr'],ep['psi'],ep['plx_factor'],ep['ast_obs'],ep['ast_err'],
             g['phot_g_mean_mag'],g['bp_rp'],g['tentative_parallax_bias'],source_id=int(g['source_id']),
             transit_id=ep['transit_id'],ipd_frac_multi_peak=g['ipd_frac_multi_peak'],
             perspective=dr4.perspective_inputs(g),run_jackknife='auto')

def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('--out',default='real96.csv')
    pa.add_argument('--data',type=Path,default=ROOT.parent/'newtest/SB.json')
    pa.add_argument('--selection',type=Path,default=ROOT.parent/'newtest/selection.csv')
    a=pa.parse_args()
    data=json.loads(a.data.read_text())
    order=[r['source_id'] for r in csv.DictReader(a.selection.open())]
    if set(data)!=set(order) or len(order)!=96:raise ValueError('Expected the full preselected sample of 96 SB1s')
    basic={sid:direct_5p(data[sid]) for sid in order}
    pair=np.array([(basic[sid],data[sid]['metadata']['parallax']) for sid in order],float)
    pair=pair[np.isfinite(pair).all(axis=1)];res=abs(pair[:,0]-pair[:,1]);rho=np.corrcoef(pair.T)[0,1]
    print('Direct ast_obs 5p vs Gaia. n=%i, corr=%.8f, median abs error %.8f mas, median abs naive double-count error %.8f mas'%(len(pair),rho,np.median(res),np.median(abs(pair[:,0]))),flush=True)
    assert rho>.95 and np.median(res)<np.median(abs(pair[:,0]))
    rows=[]
    with (ROOT/Path(a.out).name).open('x',newline='') as f:
        for k,sid in enumerate(order,1):
            d=data[sid];start=time.process_time()
            r=real_fit(d)
            # Only now access the SB1 period. It had no role in the search.
            sb=float(d['summary']['P_nss']);p=float(r.get('period_days',np.nan))
            ok=math.isfinite(p) and abs(p/sb-1)<.05
            entry=dict(draw=k,source_id=sid,G=d['summary']['G'],P_SB1_days=sb,n_usable=len(d['epochs']['ast_obs']),
                gaia_plx_mas=d['metadata']['parallax'],plx_5p_direct_mas=basic[sid],
                perspective_corrected=int(r['perspective_corrected']),reason=why(r),
                match5=int(ok),accepted_match5=int(ok and r['in_catalog']),cpu_s=time.process_time()-start)
            for key in FIT:
                val=r.get(key)
                entry[key]=int(val) if isinstance(val,(bool,np.bool_)) else val
            rows.append(entry)
            if k==1:
                w=csv.DictWriter(f,fieldnames=list(entry));w.writeheader()
            w.writerow(entry);f.flush()
    print(Counter(r['reason'] for r in rows))
    for key in ('triage_pass','first_pass','in_catalog','match5','accepted_match5','perspective_corrected','cpu_s'):
        print(key,sum(r[key] for r in rows))
    for r in rows:
        if r['match5'] or r['in_catalog']:print(r['source_id'],r['P_SB1_days'],r['period_days'],r['reason'])
if __name__=='__main__':main()
