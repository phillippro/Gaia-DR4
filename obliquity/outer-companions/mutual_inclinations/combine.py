"""Posterior diagnostic for the 16 primary nonannual motion signals.
No membership is assigned using a best-fit mass. The single-orbit interpretation
is conditional, and host selection on a detectable signal is explicit."""
from common import *
from geometry import ratio,AX,quant,surfaces,normal_nodes,summarize as modelstat
from ranks import summarize,lorho,Z84
from scipy.stats import spearmanr
from scipy.special import logsumexp
from detection import selection_curve
import sys
def getpath(h,k,j):return R/'draws'/(h.replace(' ','_')+'_'+k+'_'+str(j)+'.npz')
def collect(h,keys):
    batches=[];meta=[]
    for key in keys:
        for j in [0,1]:
            with np.load(getpath(h,key,j)) as f:
                v=np.column_stack([f['chain'],f['loglike'],f['otherlike']])
                assert np.isfinite(v).all()
                assert abs(float(f['rho']))<1e-9
                batches.append(v)
                meta.append(dict(tag=key+str(j),logz=float(f['logz']),anc=int(f['history'][-1,2])))
    return batches,meta
def stats(x,w):
    return quant(x,w,[.16,.5,.84])
def post_curve(r,inc,weights,axis=AX):
    # Compress the empirical posterior by equal-mass quadrature for efficiency.
    ii,ww=normal_nodes(r['in_i'],r['in_lo'],r['in_hi'],4)
    lookup=quant(inc,weights,(np.arange(256)+.5)/256)
    ci=np.cos(np.deg2rad(ii));co=np.cos(np.deg2rad(lookup))
    k=np.exp(-2*axis)
    # Symmetric function eliminates sign ambiguity.
    b=np.sqrt((1-ci[:,None]**2)*(1-co**2))
    a=ci[:,None]*co
    from scipy.special import i0e
    w=np.repeat(ww,256)/256;out=[]
    for j in range(0,len(k),24):
        x=k[j:j+24,None]
        term=(np.exp((b+a-1).ravel()*x)+np.exp((b-a-1).ravel()*x))*i0e(b.ravel()*x)
        out.append((term@w)*x[:,0]/(-np.expm1(-2*x[:,0])))
    return np.concatenate(out)
def logweights(v,scheme):
    if scheme=='shared25':return v[:,8]-v[:,7]
    if scheme=='period25':return np.where(v[:,0]<=25,0.,-np.inf)
    if scheme=='low_e':return np.where(v[:,1]<=.6,0.,-np.inf)
    if scheme=='massed':return -np.log(v[:,3])*.5
    return np.zeros(len(v))
def run(keys=('fit',),tag='quick',n=30000,model=False):
    a=[r for r in build_gaia() if r['was_primary']]
    allchains={r['host']:collect(r['host'],keys) for r in a}
    output=[];checks=[];alt=[];leave=[];population=[];focus=[];altchecks=[]
    if model:
        grids=read(R/'orientation_trials.csv')
        selection=[]
        for r in a:
            values=[v for v in grids if v['host']==r['host']]
            assert len(values)==21
            selection.append(selection_curve(r,col(values,'abs_cos_i'),col(values,'efficiency')))
    for scheme in ['reference','shared25','period25','low_e','massed']+[key+str(j) for key in keys for j in [0,1]]:
        rng=np.random.default_rng(260127)
        X=abs(wrap(half(rng.normal(size=(n,len(a)))/Z84,col(a,'lambda_lo'),col(a,'lambda_deg'),col(a,'lambda_hi'))))
        pri=half(rng.normal(size=(n,len(a)))/Z84,col(a,'in_lo'),col(a,'in_i'),col(a,'in_hi'))
        dest=[];p13=[];hosts=[];curves=[];ess=[];io=[];priorcorr=[];sim_mass=[]
        for j,r in enumerate(a):
            h=r['host'];batches,mdata=allchains[h]
            if scheme in [z['tag'] for z in mdata]:
                chain=batches[[z['tag'] for z in mdata].index(scheme)]
            else:chain=np.vstack(batches)
            s=logweights(chain,scheme)
            if np.all(np.isneginf(s)):raise ValueError((h,scheme))
            w=np.exp(s-logsumexp(s))
            inc=np.rad2deg(np.arccos(abs(chain[:,2])))
            neff=1/(w@w);ess.append(neff)
            ids=rng.choice(len(w),size=n,p=w)
            tilt=amin(pri[:,j],inc[ids]);frac=float(np.clip(w@(chain[:,3]<13),0.,1.))
            dest.append(tilt);hosts.append(h);p13.append(frac)
            io.append(inc[ids]);sim_mass.append(chain[ids,3])
            if model and scheme in ['reference','shared25','period25','low_e']:
                curves.append(post_curve(r,inc,w))
            if scheme in ['reference','shared25','period25','low_e','massed']:
                altchecks.append(dict(host=h,scheme=scheme,importance_ESS=neff,tilt50=np.median(tilt),
                     frac_m13=frac,n=len(chain)))
            if scheme=='reference':
                i=stats(inc,w);m=stats(chain[:,3],w);period=stats(chain[:,0],w)
                lo,med,hi=np.quantile(tilt,[.16,.5,.84])
                pwin=w@(np.abs(chain[:,0]/period[1]-1)<=.10)
                output.append(dict(host=h,inner=r['inner'],lambda_deg=r['lambda_deg'],lambda_minus=r['lambda_lo'],lambda_plus=r['lambda_hi'],
                     in_i=r['in_i'],P16=period[0],P50=period[1],P84=period[2],frac_period_within10=pwin,
                     mass16=m[0],mass50=m[1],mass84=m[2],frac_mass_below13=frac,
                     i_fold16=i[0],i_fold50=i[1],i_fold84=i[2],tilt16=lo,tilt50=med,tilt84=hi,
                     frac_min_gt20=np.mean(tilt>20),best_fit_min=r['tilt_min'],beyond_acc=r['beyond_acc'],status=r['status']))
                # Report repeatability, without treating particles as independent samples.
                imed=[np.median(np.rad2deg(np.arccos(abs(x[:,2]))))for x in batches]
                zs=[x['logz']for x in mdata]
                ms=[np.mean(x[:,3]<13) for x in batches]
                diff=np.ptp(imed)
                checks.append(dict(host=h,range_median_i=diff,range_frac_low_mass=np.ptp(ms),range_logZ=np.ptp(zs),
                     min_ancestors=min(b['anc'] for b in mdata),**{'i_med_'+u['tag']:q for u,q in zip(mdata,imed)}))
        Y=np.column_stack(dest);p13=np.asarray(p13)
        def rho(mask):
            return lorho(X[:,mask],Y[:,mask])
        allmask=np.ones(len(a),bool)
        median_r=spearmanr(col(a,'abs_lambda'),np.median(Y,axis=0))[0]
        score=rho(allmask)
        info=dict(variant=scheme,N=len(a),rho_of_medians=median_r,min_ESS=min(ess),**summarize(score))
        alt.append(info)
        print(scheme,*(round(info[k],4) for k in ['rho_of_medians','q50','q025','q975','fraction_positive','min_ESS']),flush=True)
        if scheme=='reference':
            for j,h in enumerate(hosts):
                leave.append(dict(omitted=h,**summarize(rho(np.arange(len(hosts))!=j))))
            # Conditional on each simulated mass draw, redo ranks among planet-sized companions.
            M=(np.column_stack(sim_mass)<13)
            def masked_ranks(vals,valid):
                return valid*np.argsort(np.argsort(np.where(valid,vals,np.inf),axis=1),axis=1)
            N=M.sum(1);valid=(N>=4);u=masked_ranks(X,M)-masked_ranks(Y,M)
            a1=1-6*(u*u).sum(1)[valid]/(N[valid]*(N[valid]**2-1))
            focus.append(dict(subset='draw_mass_below13',median_N=np.median(N[valid]),fraction_retained=valid.mean(),**summarize(a1)))
            for label,z in [('p_planet_gt_0.5',p13>.5),('p_planet_gt_0.8',p13>.8),('above_acc',col(a,'beyond_acc')==1),
                      ('no_stellar_multiples',col(a,'stars')==1),('giant_inners',col(a,'in_mass_mj')>=.3),
                      ('no_overlap',np.array([r['host'] not in {b['host'] for b in build_joint()} for r in a]))]:
                if sum(z)>2:focus.append(dict(subset=label,median_N=sum(z),fraction_retained=1.,**summarize(rho(z))))
        if scheme=='reference':
            # Matched overlapping hosts, summarizing even when no fitted planet is established.
            overlap={z['host']:z for z in build_joint()}
            compared=[]
            for r0 in output:
                name=r0['host']
                if name not in overlap:continue
                q=overlap[name]
                compared.append(dict(host=name,inner=q['inner'],abs_lambda=q['abs_lambda'],astrometry_minimum=r0['tilt50'],
                    astro_lo=r0['tilt16'],astro_hi=r0['tilt84'],joint_minimum=q['tilt_min'],
                    joint_lo=q['tilt_min']-q['tilt_lo'],joint_hi=q['tilt_min']+q['tilt_hi']))
            write(tag+'_overlap.csv',compared)
        if curves:
            aa=np.linspace(AX[0],AX[-1],136);bb=np.linspace(-5,5,201)
            vals=np.array([surfaces(r,c,aa,bb) for r,c in zip(a,curves)])
            population.append(modelstat(vals.sum(0),aa,bb,1.,scheme,a))
            if scheme=='reference':
                norm=np.array([surfaces(r,c,aa,bb) for r,c in zip(a,selection)])
                population.append(modelstat((vals-norm).sum(0),aa,bb,1.,'selection_scenario',a))
                for j,h in enumerate(hosts):population.append(modelstat(vals.sum(0)-vals[j],aa,bb,1.,'omit_'+h,a))
                for threshold in [.5,.8]:
                    subset=p13>threshold
                    if sum(subset)>2:population.append(modelstat(vals[subset].sum(0),aa,bb,1.,'mass_probability_gt_'+str(threshold),np.array(a)[subset]))
    for nm,v in [('orbits',output),('checks',checks),('draw_correlations',alt),('mass_checks',focus),
              ('leave_one_out',leave),('sensitivity',altchecks),('population',population)]:
        if v:write(tag+'_'+nm+'.csv',v)
if __name__=='__main__':
    if '--primary' in sys.argv:run(('refined',),'astro',model=True)
    elif '--intermediate' in sys.argv:run(('deep',),'intermediate',model=True)
    else:run()
