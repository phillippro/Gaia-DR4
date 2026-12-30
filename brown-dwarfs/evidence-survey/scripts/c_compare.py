"""Calibrated influence of a held-out GRAVITY map near HD 206893 c.

Treat a failed calibration as uniform within the original search square,
independently of the orbit hypothesis. This is a sensitivity calculation.
Retain the failed importance and interpolation diagnostics, and never compare
the scores of different calibrations as independent measurements.
"""
from robust_summary import *
def compute():
    src=read('results/c_update.csv')
    grid={tuple(r[k] for k in ('night','prior','sigma','small','large')):r for r in read('results/c_grid_check.csv')}
    out=[]
    for x in src:
        if int(x['task'])>=8:continue
        a,b=float(x['ln_priorpred']),float(x['ln_pred'])
        assert abs((b-a)-float(x['ln_update']))<1.e-5
        g=grid.get(tuple(x[k] for k in ('night','prior','sigma','small','large')))
        # Calibration alternatives have a random subpixel interpolation
        # check. Only standard has additional complete grids.
        r={k:x[k] for k in ('night','variant','prior','sigma','small','large','edge1','p95','max_err','ln_priorpred','ln_pred',
                            'ln_update','min_eff','highest','lo','hi','max_split','outside')}
        r.update(importance_ok=int(float(x['min_eff'])>=100 and float(x['highest'])<=.05 and float(x['max_split'])<=.25 and
                                   float(x['hi'])-float(x['lo'])<=.7 and float(x['outside'])<=.01),
                 interpolation_ok=int(float(x['p95'])<.01 and float(x['max_err'])<.15 and float(x['edge1'])<.02))
        r['extra_grids']=int(g is not None and x['variant']=='standard')
        r['checked']=int(r['importance_ok'] and r['interpolation_ok'] and (not r['extra_grids'] or g['numerical_flag']=='0'))
        for eta in (.01,.10,.50):
            def update(s):return lse([log(eta),s+log1p(-eta)])
            aa=update(a);bb=update(b);k=str(int(100*eta))
            r['ln_robust_'+k]=bb-aa
            r['p_bad_small_'+k]=eta*exp(-aa)
            r['p_bad_large_'+k]=eta*exp(-bb)
            assert min(0.,b-a)-1.e-8<=bb-aa<=max(0.,b-a)+1.e-8
        out.append(r)
    summary('c_screen',out);g=[]
    for key,rs in sorted(group(out,'night small large').items()):
        for case in ['all','main','hot','quoted','small_sigma','standard']:
            a=[r for r in rs if case=='all' or (case=='small_sigma' and float(r['sigma'])<=.3) or
               (case=='standard' and r['variant']=='standard') or r['prior']==case]
            x=dict(zip(('night','small','large'),key),group=case,n=len(a),tested=sum(r['checked'] for r in a))
            stable=[r for r in a if r['checked']]
            if stable:
                join(x,stable,'ln_update ln_priorpred ln_robust_1 ln_robust_10 ln_robust_50 p_bad_small_10')
                x['calibrations']=len(set(r['variant'] for r in stable))
                x['grids_checked']=sum(r['extra_grids'] for r in stable)
            g.append(x)
    summary('c_response',g)
if __name__=='__main__':compute()
