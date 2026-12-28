"""Sensitivity at the actual projected stellar angles and quoted inclination precision.
The outer likelihoods here are Gaussian approximations, without any selection model.
"""
from common import *
from ranks import lorho,Z84,distribution,centered
from scipy.stats import qmc,spearmanr
from geometry import AX,curve,quant
from scipy.special import ndtr,ndtri
def median_curve(r,N=512):
    # Tabulate median minimum tilt for outer inclination likelihoods centered
    # at each trial value. Mirror symmetry is used on the outer mean.
    cent=np.arange(0,90.01,.125)
    points=qmc.Sobol(2,scramble=True,seed=385311).random_base2(int(np.log2(N)))
    sd=(r['out_lo']+r['out_hi'])/(2*Z84)
    i=half(ndtri(points[:,0])/Z84,r['in_lo'],r['in_i'],r['in_hi'])
    t0=ndtr(-cent/sd);t1=ndtr((180.-cent)/sd)
    j=cent[:,None]+sd*ndtri(t0[:,None]+(t1-t0)[:,None]*points[:,1])
    return cent,np.median(amin(i,j),axis=1)
def run():
    rs=[r for r in build_joint() if r['planetary']]
    n=20000
    obs=col(rs,'abs_lambda');m=len(rs)
    rng=np.random.default_rng(1209734)
    line=np.broadcast_to(obs,(n,m))
    a,counts=distribution(tuple(sorted(centered(obs))),tuple(sorted(centered(obs))))
    critical=sorted(set(a[counts>0]))
    # smallest absolute rank statistic with exact tail <= 5%
    crit=min(u for u in critical if counts[a>=u].sum()/counts.sum()<=.05)/(centered(obs)@centered(obs))
    inner=col(rs,'in_i')
    ci=np.cos(np.deg2rad(inner))
    error=(col(rs,'out_lo')+col(rs,'out_hi'))/(2*Z84)
    ground=np.deg2rad(rng.uniform(0,360,(n,m)))
    random=rng.random((n,m))
    err=rng.normal(size=(n,m))
    curves=[median_curve(r,1024) for r in rs]
    checks=[]
    for j,r in enumerate(rs):
        a0=np.interp(fold(r['out_i']),*curves[j])
        checks.append(dict(host=r['host'],abs_lambda=r['abs_lambda'],published_di=r['tilt_min'],approx_di=a0,outer_sigma=error[j]))
    write('observed_precision.csv',checks)
    ll=np.sum([np.log(np.maximum(curve(r),1.e-270)) for r in rs],axis=0)
    w=np.exp(ll-ll.max());w[[0,-1]]*=.5;w/=w.sum()
    widths=np.rad2deg(np.exp(AX))
    scaleq=quant(widths,w,ps=[.16,.5,.84])
    shared=rng.choice(widths,size=n,p=w)[:,None]
    observed=spearmanr(obs,col(rs,'tilt_min'))[0]
    print('Constant width 16, 50, 84 percentiles',scaleq,'observed rho',observed,flush=True)
    sim=[];hist=[]
    for width,ratio in [(8.,1.),(16.4,1.),(25.,1.),('posterior',1.),(12.,1.),(12.,2.),(12.,3.)]:
        Sigma=shared if width=='posterior' else width
        k=np.deg2rad(Sigma*np.where(line>30.,ratio,1.))**-2
        c=1+np.log1p(random*np.expm1(-2*k))/k
        co=c*ci+np.sqrt((1-ci**2)*(1-c**2))*np.cos(ground)
        o=np.rad2deg(np.arccos(np.clip(co,-1,1)))
        center=90-np.abs(((o+err*error)%180)-90)
        est=np.array([np.interp(center[:,j],*curves[j])for j in range(m)]).T
        values=[]
        for name,metric in [('true_plane',np.arccos(abs(c))),('noise_free_minimum',amin(inner,o)),
                            ('point_inclinations',amin(inner,center)),('median_minimum',est)]:
            score=lorho(line,metric)
            row=dict(width=width,width_ratio=ratio,summary=name,n_hosts=m,simulations=n,
                mean_rho=score.mean(),r025=np.quantile(score,.025),r975=np.quantile(score,.975),
                critical_rho=crit,reject_fraction=(abs(score)>=crit-1e-10).mean(),
                positive_reject=(score>=crit-1e-10).mean(),negative_reject=(score<=-crit+1.e-10).mean())
            if name=='median_minimum':
                row.update(at_least_observed=np.mean(score>=observed-1.e-10),
                           at_most_observed=np.mean(score<=observed+1.e-10))
                bins,cnt=np.unique(np.round(score,7),return_counts=True)
                hist.extend(dict(scale=width,ratio=ratio,rho=v,count=t) for v,t in zip(bins,cnt))
                print('Rank right tail at observed',width,ratio,row['at_least_observed'],flush=True)
            else:row.update(at_least_observed='',at_most_observed='')
            values.append((round(row['mean_rho'],3),round(row['reject_fraction'],3)))
            sim.append(row)
        print(width,ratio,values,flush=True)
    write('observed_design.csv',sim)
    write('observed_null_histograms.csv',hist)
    write('constant_width.csv',[dict(sigma16=scaleq[0],sigma50=scaleq[1],sigma84=scaleq[2])])
if __name__=='__main__':run()
