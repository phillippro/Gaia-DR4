"""Summarize global peak selection, sensitivity to phase reference, and the
alternating-DIT diagnostic. No assumed error shrinkage from shared photons.
Use the source measurements exactly once per run.
"""
import numpy as np,csv,sys
from pathlib import Path
D=Path(__file__).resolve().parent
R=D/'astrometry'
def load(n):
    with open(R/(n+'.csv')) as f:return list(csv.DictReader(f))
def save(n,rows):
    with open(R/(n+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def xy(r):
    if isinstance(r,list):return np.array([xy(v) for v in r])
    return np.array([r['east'],r['north']],float)
def cv(a):
    return dict(eE=np.sqrt(a[0,0]),eN=np.sqrt(a[1,1]),rho=a[0,1]/np.sqrt(a[0,0]*a[1,1]))
def spread(v,ref):
    r=np.linalg.norm(v-ref,axis=1)
    return dict(n=len(v),peak_E=ref[0],peak_N=ref[1],median_E=np.median(v[:,0]),median_N=np.median(v[:,1]),
                frac_1=np.mean(r<1.),q50=np.median(r),q68=np.quantile(r,.68),q95=np.quantile(r,.95),maxdist=np.max(r))
def report(night):
    base='solutions_'+night+'_'
    s={r['test']:r for r in load(base+'standard')}
    r=s['all'];center=xy(r)
    pub=None
    if r.get('dist','')!='':pub=center-np.array([r['offset_E'],r['offset_N']],float)
    sense=[]
    for f in sorted(R.glob(base+'*.csv')):
        t=load(f.stem)[0]
        if t['night']!=night:continue
        sense.append(dict(night=night,variant=t['variant'],east=t['east'],north=t['north'],
                           gap=t['gap'],to_main=np.linalg.norm(xy(t)-center),to_public=t.get('dist','')))
    assert len(sense)==24,len(sense)
    variants={a['variant']:xy(a) for a in sense}
    dist=lambda x:np.linalg.norm(x-center)
    summary=dict(hd=r['hd'],night=night,mjd=r['avg_epoch'],n_files=r['nfiles'],n_rows=r['nrow'],
         east=center[0],north=center[1],formal_E=r['formal_E'],formal_N=r['formal_N'],formal_rho=r['formal_rho'],
         gap=r['gap'],delta_pub=r.get('dist',''),variant_max=max(a['to_main'] for a in sense),
         ref_delta=np.linalg.norm(variants['before']-variants['after']),alt_met=dist(variants['pipeline']),
         avg_ref=dist(variants['time']),parity=np.linalg.norm(xy(s['even'])-xy(s['odd'])),
         omit_file=max([dist(xy(t)) for k,t in s.items() if k.startswith('drop_f')]+[0.]),
         omit_baseline=max(dist(xy(t)) for k,t in s.items() if k.startswith('omit_b')),
         omit_scope=max(dist(xy(t)) for k,t in s.items() if k.startswith('omit_t')),
         earlylate=np.linalg.norm(xy(s['early'])-xy(s['late'])))
    if pub is not None:summary.update(pub_E=pub[0],pub_N=pub[1])
    signed=load('signed_'+night)
    r0=float(signed[0]['gain'])
    assert abs(r0-float(r['gain']))<.1
    summary['num_sign_trials']=len(signed)-1
    summary['sign_exceed_plus_one']=sum(float(g['gain'])>=r0-1.e-6 for g in signed)/len(signed)
    summary['weighted']=load('weighted_'+night)[0]['shift']
    trans=load('shift_'+night)
    small=[float(g['error']) for g in trans if .01<float(g['length'])<=.5+1.e-9]
    if small:summary.update(translation_max=max(small),translation_n=len(small))
    boot=[]
    for variant in ['standard','pipeline']:
        q=variants[variant]
        for mode in ('dit','nested','file','block'):
            b=load('draws_%s_%s_%s'%(night,variant,mode))
            assert int(b[0]['draw'])==0
            v=xy(b[1:])
            C=np.cov(v.T)
            info=dict(night=night,variant=variant,mode=mode,**spread(v,q),**cv(C))
            if pub is not None:
                delta=np.linalg.norm(v-pub,axis=1)
                info.update(pub_1=np.mean(delta<1.),pub_02=np.mean(delta<.20))
            boot.append(info)
            if variant=='standard':
                summary['bootstrap_'+mode]=info['frac_1']
                summary['scale_'+mode]=info['q68']
                if mode=='nested':
                    Cn=C
                    near=np.linalg.norm(v-q,axis=1)<1.
                    local=np.cov(v[near].T) if sum(near)>10 else Cn
                    if (~near).any():
                        far=v[~near]
                        summary.update(alias_n=len(far),alias_east=np.median(far[:,0]),alias_north=np.median(far[:,1]))
                    summary['near_rate']=near.mean()
    save('quality_'+night,[summary]);save('reductions_'+night,sense);save('bootstrap_'+night,boot)
    delta=variants['before']-variants['after']
    # Sensitivity covariance: independent resampling of science files and
    # integrations, plus a half-bracket phase-reference offset. Explicitly
    # gauge the effect of treating the full even-odd split as a systematic.
    conservative=local+np.outer(delta,delta)*.25
    even=xy(s['even']);odd=xy(s['odd'])
    paired=(even+odd)/2.
    dp=even-odd
    errors=[]
    for name,c,C in [('global',center,Cn),('cluster',center,local),('bracket',center,conservative),
                     ('equal',paired,conservative),('split',paired,conservative+np.outer(dp,dp)*.25)]:
        errors.append(dict(hd=r['hd'],night=night,mode=name,mjd=summary['mjd'],east=c[0],north=c[1],**cv(C)))
    save('empirical_'+night,errors)
    print(night,summary['n_files'],center,[(x['mode'],round(x['q68'],3),round(x['frac_1'],3)) for x in boot[:4]])
if __name__=='__main__':
    for n in sys.argv[1:]:report(n)

