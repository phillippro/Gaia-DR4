"""Astrometry-only fit sensitivity. No use of lambda to choose any model."""
import sys,time
from common import *
sys.path.insert(0,str(Path('../epoch_study').resolve()))
from census import system, power, epochs,JUP
import census
from orbits import solve,physical
from scipy.optimize import minimize
from scipy.stats import spearmanr
census.R=E
def model_inputs():
    g=build_gaia();allpars=by(E/'gaia_hosts.csv');profiles=by(E/'targets.csv');data=epochs()
    for r in g:
        h=r['host'];v=allpars[h];p=profiles[h]
        s={k:float(v[k]) for k in ['period_d','dist_pc','star_msun']}
        o=system(s,data[r['source_id']])
        assert len(o['t'])==int(float(v['N']))
        yield h,r,s,o,p,data[r['source_id']]
def refine(st,o,prof):
    pm=max(.6,5*st['period_d']/365.25)
    per=np.unique(np.r_[np.geomspace(pm,25,105),1/np.linspace(1/8,1/pm,50),float(prof['period_scan_yr']),10.,15.,25.])
    ep=[[0.,0.]]+[[e,f] for e in (.25,.5,.6,.7,.85) for f in np.arange(20)*np.pi/10]
    P=np.repeat(per,len(ep));ecc,m0=np.tile(np.array(ep),(len(per),1)).T
    # Include previous best, also re-evaluate directly from the underlying observations.
    P=np.r_[P,float(prof['P_yr'])];ecc=np.r_[ecc,float(prof['ecc'])];m0=np.r_[m0,float(prof['phase_rad'])]
    def evaluate(p,e,m):
        costs=[];coeff=[]
        for i in range(0,len(p),512):
            k=slice(i,i+512)
            cv,b=solve(o,p[k],e[k],m[k]);costs.append(cv);coeff.append(b)
        alpha,inc,mass=physical(np.vstack(coeff),p,st)
        return np.concatenate(costs),inc,mass
    cost,inc,mass=evaluate(P,ecc,m0)
    assert abs(cost[-1]/(o['z']@o['z'])-float(prof['rss_fraction']))<2e-7
    assert abs(inc[-1]-float(prof['folded_i_deg']))<.005
    def fn(u):
        return solve(o,[np.exp(u[0])],[u[1]],[u[2]])[0][0]
    scenarios=[('refit',25,.85),('ecc70',25,.70),('ecc50',25,.50),('circular',25.,0.),('period10',10,.85)]
    for _,pmax,emax in scenarios:
        ok=(P<=pmax+1e-7)&(ecc<=emax+1e-7)
        pool=np.flatnonzero(ok)
        best=pool[np.argsort(cost[pool])]
        starts=[];opt=[]
        for k in best:
            if not all(abs(np.log(P[k]/P[l]))>.13 or abs(ecc[k]-ecc[l])>.28 for l in starts):continue
            starts.append(k)
            if emax>0:
                v=minimize(fn,(np.log(min(P[k],pmax)),min(ecc[k],emax),m0[k]),method='L-BFGS-B',
                      bounds=[(np.log(pm),np.log(pmax)),(0,emax),(None,None)],options={'maxiter':100})
                if np.isfinite(v.fun):opt.append(v.x)
            else:
                from scipy.optimize import minimize_scalar
                v=minimize_scalar(lambda u:fn([u,0,0]),bounds=(max(np.log(pm),np.log(P[k])-.1),min(np.log(pmax),np.log(P[k])+.1)),method='bounded')
                opt.append((v.x,0,0))
            if len(starts)>=4:break
        z=np.array(opt)
        pv=np.exp(z[:,0]);ev=z[:,1];mv=z[:,2];c,i,ms=evaluate(pv,ev,mv)
        cost=np.r_[cost,c];P=np.r_[P,pv];ecc=np.r_[ecc,ev];m0=np.r_[m0,mv];inc=np.r_[inc,i];mass=np.r_[mass,ms]
    # For each choice, select a single minimum without conditioning on the obliquity.
    idx={}
    for label,pmax,emax in scenarios:
        ok=(P<=pmax+1e-7)&(ecc<=emax+1e-7)
        idx[label]=np.argmin(np.where(ok,cost,np.inf))
    ref=cost.min()
    for tol in [.01,.03,.1]:
        ok=(cost<=ref*(1+tol))
        # Extreme inclinations from acceptable sampled models, *not* optimized limits.
        for mode,z in [('highest_i',-inc),('lowest_i',inc),('lowest_e',ecc+1e-5*cost/ref),('shortest_P',P+1e-6*cost/ref)]:
            idx[mode+'_'+str(round(tol*100))]=np.argmin(np.where(ok,z,np.inf))
    # Low mass scaling selected here is a diagnostic on the unconstrained grid only.
    for bound in (13,80):
        mask=(mass<=bound)
        if np.any(mask):idx['grid_scale_le'+str(bound)]=np.argmin(np.where(mask,cost,np.inf))
    def row(k):
        return dict(P_yr=P[k],e=ecc[k],phase_rad=m0[k],mass_scale=mass[k],fold_i=inc[k],
            rss=cost[k],rel_rss=cost[k]/ref,dlnL=(len(o['z'])-o['q'].shape[1])/2*np.log(cost[k]/ref))
    return {name:row(k) for name,k in idx.items()}
def main():
    rows=[];start=time.time()
    for h,r,s,o,p,data in model_inputs():
        d=refine(s,o,p);print(h,round(time.time()-start,1),*(round(d[k]['fold_i'],1) for k in ('refit','ecc70','ecc50','circular','highest_i_3','lowest_i_3')),flush=True)
        for case,v in d.items():
            rows.append(dict(host=h,primary=r['was_primary'],case=case,lambda_abs=r['abs_lambda'],
                    in_i=r['in_i'],tilt_min=amin(r['in_i'],v['fold_i']),**v))
        write('arc_models.csv',rows)
    tests=[]
    for case in dict.fromkeys(a['case'] for a in rows):
        use=[a for a in rows if a['case']==case and a['primary']]
        if len(use)!=16:continue
        rho=spearmanr(col(use,'lambda_abs'),col(use,'tilt_min'))[0]
        tests.append(dict(case=case,n=len(use),rho=rho,median_rss_increase_percent=100*np.median(col(use,'rel_rss')-1),
                  max_rss_increase_percent=100*(max(col(use,'rel_rss'))-1),median_dlnL=np.median(col(use,'dlnL')),
                  max_dlnL=max(col(use,'dlnL')),above13=sum(col(use,'mass_scale')>13)))
    write('arc_tests.csv',tests)
if __name__=='__main__':main()
