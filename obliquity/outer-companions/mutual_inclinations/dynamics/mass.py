"""Post hoc stress tests for the mass versus projected-angle ordering."""
from physics import *
import itertools, math
from scipy.stats import rankdata, spearmanr
def strat(x,y,gr):
    # Keep pooled ranks. Permute within existing groups and measure deviations
    # from the stratified permutation mean, not from unconditioned zero.
    u=rankdata(x);v=rankdata(y); d=0.;xx=0.;yy=0.;dist=np.array([0.])
    for z in np.unique(gr):
        ix=gr==z;a=u[ix]-u[ix].mean();b=v[ix]-v[ix].mean()
        d+=a@b;xx+=a@a;yy+=b@b
        d0=np.array(list(itertools.permutations(a)))@b
        dist=(dist[:,None]+d0).ravel()
    return d/np.sqrt(xx*yy), np.mean(abs(dist)>=abs(d)-1.e-8),len(dist)
def main():
    T,N,S=readstars()
    j=read(RESULT/'joint_pairs.csv'); ext=by(PARENT/'results/published_joint_fits.csv')
    other=read(HERE/'outer.csv')
    pools={}
    for r in other:
        h=r['hostname']
        if h not in N or h in ext or not int(N[h]['angle_ok']):continue
        if float(r['pl_orbper']) < max(100.,5*float(N[h]['period_d'])):continue
        if r['rv_flag']!='1' or not r['pl_msinij'] or num(r['pl_msinijlim'])!=0:continue
        a=dict(host=h,inner=N[h]['planet'],lambda_deg=N[h]['lambda_deg'],abs_lambda=abs(float(N[h]['lambda_deg'])),
               lambda_err=N[h]['err_deg'],angle_ref=N[h]['angle_ref'],epoch_clean=S[h]['use'],
               outer=r['pl_name'],msini=float(r['pl_msinij']),period_day=float(r['pl_orbper']),
               msini_ref=ref(r,'pl_msinij'))
        pools.setdefault(h,[]).append(a)
    group=[max(pools[h],key=lambda v:v['msini']) for h in sorted(pools)]
    save('extra_rv.csv',group)
    alt={'HD 118203':11.7,'HAT-P-11':133.9,'HAT-P-17':19.,'HAT-P-2':9.,'WASP-53':4.}
    summary=[]; stratified=[]
    def add(label,x,y):
        r=test(x,y);summary.append(dict(comparison=label,**r))
        print(label,r['n'],round(r['rho'],4),round(r['p_two_sided'],5))
    for name,g in [('published',j),('planets',[t for t in j if int(t['planetary'])]),
                 ('giant_inner',[t for t in j if not int(t['benchmark'])]),
                 ('epoch_selected',[t for t in j if int(t['was_primary'])])]:
        v=lambda k: np.array([float(t[k]) for t in g])
        m=v('outer_mass_mj'); l=v('abs_lambda')
        altl=np.array([alt.get(t['host'],float(t['abs_lambda'])) for t in g])
        mini=np.array([float(ext[t['host']]['msini_Mj']) for t in g])
        add(name+'_mass',l,m); add(name+'_msini',l,mini);add(name+'_alt_angles',altl,m)
        aR=v('a_Rstar');Mstar=np.array([float(T[r['inner']]['st_mass'])for r in g])
        if name not in ['published','planets']:continue
        tide=v('in_mass_mj')**2/Mstar**2*aR**(-6)
        add(name+'_outer_mass_vs_tidal_proxy',m,tide)
        add(name+'_abs_lambda_vs_tidal_proxy',l,tide)
        for lab,gr in [('tidal_flag',np.array([t['tide_proxy']=='stronger' for t in g])),
                 ('split_tidal_proxy',tide>=np.median(tide)),
                 ('split_inner_mass',v('in_mass_mj')>=np.median(v('in_mass_mj'))),
                 ('split_inner_period',v('in_period_d')>=np.median(v('in_period_d')))]:
            rho,p,n=strat(l,m,gr)
            stratified.append(dict(sample=name,strata=lab,n0=int(sum(~gr)),n1=int(sum(gr)),within_rank_r=rho,p=p,N_perm=n))
            print(name,lab,round(rho,4),round(p,5),n)
    for name,g in [('outside_published_hosts',group),('outside_clean',[t for t in group if int(t['epoch_clean'])]),
         ('outside_msini_above_03',[t for t in group if t['msini']>=.3]),
         ('outside_period_max',[max(pools[h],key=lambda v:v['period_day']) for h in sorted(pools)])]:
        add(name,[t['abs_lambda']for t in g],[t['msini']for t in g])
    save('mass_checks.csv',summary);save('within_strata.csv',stratified)
if __name__=='__main__':main()
