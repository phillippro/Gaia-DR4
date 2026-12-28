"""Host-level exact tests for the measured minimum mutual tilt and |lambda|."""
from common import *
from scipy.special import ndtri, expit, logit
from scipy.stats import rankdata,kendalltau,fisher_exact
from functools import lru_cache
from itertools import permutations
Z84=ndtri(.84)
def centered(x):
    # Twice mean-centered ranks, including tied ranks. All integral.
    return np.rint(2*rankdata(x)-len(x)-1).astype('int64')
@lru_cache(None)
def distribution(x,y):
    # DP over assignments to the first j hosts. Histograms of integer dot products.
    # At fixed j the count never exceeds j!, int64 suffices through n=12.
    n=len(x); assert n==len(y) and n<=12
    width=int(sum(abs(e) for e in x)*max(map(abs,y)))
    src=np.zeros(2*width+1,dtype='int64');src[width]=1
    cases={0:src}
    for a in x:
        tmp={}
        for mask,A in cases.items():
            for j,b in enumerate(y):
                if mask&(1<<j):continue
                tag=mask|(1<<j)
                if tag not in tmp:tmp[tag]=np.zeros_like(src)
                u=tmp[tag];v=a*b
                if v>0:u[v:]+=A[:-v]
                elif v<0:u[:v]+=A[-v:]
                else:u+=A
        cases=tmp
    counts=cases[2**n-1]
    assert counts.sum()==math.factorial(n)
    return np.abs(np.arange(-width,width+1)),counts
def test(x,y,seed=40201):
    a=centered(x);b=centered(y);n=len(a)
    d=a@b;rho=d/np.sqrt(float(a@a)*float(b@b))
    if n<=12:
        scores,numbers=distribution(tuple(sorted(a)),tuple(sorted(b)))
        p=numbers[scores>=abs(d)].sum()/numbers.sum();nperm=math.factorial(n)
    else:
        rng=np.random.default_rng(seed);m=0;nperm=200000
        for _ in range(nperm//5000):
            perm=np.argsort(rng.random((5000,n)),axis=1)
            m+=np.sum(abs(b[perm]@a)>=abs(d))
        p=(m+1)/(nperm+1)
    return dict(n=n,rho=rho,p_two_sided=p,reference='exact' if n<=12 else 'Monte Carlo',permutations=nperm,tau_b=kendalltau(x,y)[0])
def lorho(x,y):
    a=np.argsort(np.argsort(x,axis=1),axis=1);b=np.argsort(np.argsort(y,axis=1),axis=1)
    n=a.shape[1]
    return 1.-6.*np.sum((a-b)**2,axis=1)/(n*(n*n-1))
def sim(rs,rng,n=50000):
    # Approximate central credible quantiles, not original posterior chains.
    z=lambda:rng.normal(size=(n,len(rs)))/Z84
    x=abs(wrap(half(z(),col(rs,'lambda_lo'),col(rs,'lambda_deg'),col(rs,'lambda_hi'))))
    y=col(rs,'tilt_min');lam=logit(y/90)
    yq=90*expit(half(z(),lam-logit((y-col(rs,'tilt_lo'))/90),lam,logit((y+col(rs,'tilt_hi'))/90)-lam))
    inner=half(z(),col(rs,'in_lo'),col(rs,'in_i'),col(rs,'in_hi'))
    outer=half(z(),col(rs,'out_lo'),col(rs,'out_i'),col(rs,'out_hi'))
    yi=amin(np.clip(inner,0,180),np.clip(outer,0,180))
    return x,yq,yi
def summarize(u):
    a,b,c,d,e=np.quantile(u,[.025,.16,.5,.84,.975])
    return dict(q025=a,q16=b,q50=c,q84=d,q975=e,fraction_positive=(u>0).mean())
def main():
    a=build_joint();write('joint_pairs.csv',a)
    g=build_gaia();write('gaia_only_profiles.csv',g)
    p=[r for r in a if r['planetary']]
    h=[r for r in a if not r['benchmark']]
    x=lambda s:col(s,'abs_lambda')
    y=lambda s:col(s,'tilt_min')
    nominal={'planets':p,'all_mass':a,'original_giant_hosts':h,
        'giant_planet_pairs':[r for r in h if r['planetary']],
        'mass_upper_below_13':[r for r in p if r['outer_mass_mj']+r['mass_hi']<13],
        'prior_quality_planets':[r for r in p if r['was_primary']],
        'prior_quality_all':[r for r in a if r['was_primary']],
        'no_catalogued_stellar_pair':[r for r in p if r['stars']==1],
        'exclude_incomplete_RM':[r for r in p if r['host']!='KELT-6'],
        'planet_precise_tilt':[r for r in p if (r['tilt_lo']+r['tilt_hi'])/2<=10]}
    rows=[];sims=[];leave=[];un=[];cuts=[]
    rng=np.random.default_rng(74811)
    for label,ss in nominal.items():
        rows.append(dict(case=label,**test(x(ss),y(ss)),hosts=' | '.join(r['host'] for r in ss)))
        print(label,len(ss),*(round(rows[-1][k],5) for k in ('rho','p_two_sided','tau_b')),flush=True)
        if label not in ['planets','all_mass','original_giant_hosts','giant_planet_pairs']:continue
        xb=x(ss)>30;yb=y(ss)>20
        mat=np.array([[sum(u&v) for v in (yb,~yb)] for u in (xb,~xb)])
        cuts.append(dict(case=label,n=len(ss),large_lambda_N=sum(xb),large_tilt_in_large_lambda=mat[0,0],
            other_N=sum(~xb),large_tilt_in_other=mat[1,0],fisher_p=fisher_exact(mat)[1]))
        for r in ss:
            u=[b for b in ss if b!=r]
            leave.append(dict(case=label,omitted=r['host'],**test(x(u),y(u))))
        X,Y,I=sim(ss,rng)
        for name,T in [('published_minimum',Y),('recompute_from_inclinations',I)]:
            rho=lorho(X,T)
            sims.append(dict(case=label,method=name,n=len(ss),draws=len(rho),**summarize(rho)))
            print(name,*(round(v,4) for v in summarize(rho).values()),flush=True)
        if label=='all_mass':
            for j,r in enumerate(ss):
                un.append(dict(host=r['host'],frac_abs_lambda_gt30=np.mean(X[:,j]>30),frac_min_gt20=np.mean(Y[:,j]>20),
                        frac_both=np.mean((X[:,j]>30)&(Y[:,j]>20)),frac_recomputed_min_gt20=np.mean(I[:,j]>20)))
    for name,s in [('planets',p),('all_mass',a)]:
        alt=lambda k:np.array([k.get(r['host'],r['abs_lambda']) for r in s])
        for suffix,X,Y in [('hd118203_zhang',alt({'HD 118203':11.7}),y(s)),
             ('alternate_lambda',alt({'HD 118203':11.7,'HAT-P-11':133.9,'HAT-P-17':19,'HAT-P-2':9,'WASP-53':4}),y(s)),
             ('acute_spin_angle',np.minimum(x(s),180-x(s)),y(s)),
             ('plug_in_medians',x(s),col(s,'tilt_from_point_i')),
             ('edge_on_inner',x(s),col(s,'tilt_edge_on_inner'))]:
            rows.append(dict(case=name+'_'+suffix,**test(X,Y),hosts=' | '.join(r['host'] for r in s)))
    write('rank_tests.csv',rows);write('perturbations.csv',sims);write('leave_one_out.csv',leave)
    write('individual_thresholds.csv',un);write('thresholds.csv',cuts)
    for label,ss in [('all_with_lambda',g),('quality_flags',[r for r in g if r['was_primary']]),
                     ('beyond_acc',[r for r in g if r['beyond_acc']]),
                     ('quality_beyond_acc',[r for r in g if r['beyond_acc'] and r['was_primary']])]:
        rr=dict(scope=label,**test(x(ss),y(ss)),num_25yr=sum(r['reach_25yr'] for r in ss),
           note='Unvetted mass and incomplete orbital arcs. Diagnostic only.')
        print(label,rr,flush=True)
        if label=='all_with_lambda':checks=[]
        checks.append(rr)
    write('gaia_diagnostic.csv',checks)
if __name__=='__main__':main()
