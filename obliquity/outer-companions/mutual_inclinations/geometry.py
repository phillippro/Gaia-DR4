"""Axial von Mises-Fisher population likelihood with obliquity-dependent width.
Uses the geometry in Espinoza-Retamal et al. (2026) eqs. 8-12. We have marginal
quantiles, not the authors' posterior samples. No absolute node is imputed."""
from common import *
from scipy.special import ndtr,ndtri,i0e,logsumexp
from scipy.stats import rankdata
from functools import lru_cache
import json
from time import time
Z=ndtri(.84)
LOW,HIGH=-.5*np.log(1.e4),-.5*np.log(.1) # natural log of the radian scale
AX=np.linspace(LOW,HIGH,241)
def ratio(ci,co,k):
    # density in cos(i_out) divided by the isotropic density 1/2
    z=np.sqrt(np.maximum(0,(1-ci*ci)*(1-co*co)))
    a=k*ci*co;b=k*z
    return k/(-np.expm1(-2*k))*(np.exp(a+b-k)+np.exp(b-k-a))*i0e(b)
def med_tilt(logsigma):
    k=np.exp(-2*np.clip(logsigma,LOW,HIGH))
    v=np.empty_like(k)
    # 1 - sinh(k cos phi)/sinh k = 1/2
    ok=k<300;v[ok]=np.arcsinh(.5*np.sinh(k[ok]))/k[ok]
    v[~ok]=1.-np.log(2)/k[~ok]
    return np.rad2deg(np.arccos(np.clip(v,0.,1.)))
@lru_cache(None)
def gl(n):return np.polynomial.legendre.leggauss(n)
def normal_nodes(value,lo,hi,n,incl=True):
    # Integrate separate lower/upper halves with optional truncation of i at 0,180.
    u,w=gl(n);x=[];v=[]
    for sign,err in ((-1,lo),(1,hi)):
        width=(value if sign<0 else 180-value)
        nrm=(ndtr(width*Z/err)-.5 if incl and err>0 else .5)
        x.append(value+sign*err/Z*ndtri(.5+nrm*(u+1)*.5))
        v.append(w*nrm*.5)
    return np.concatenate(x),np.concatenate(v)/np.sum(v)
def curve(r,ni=5,no=128):
    i,wi=normal_nodes(r['in_i'],r['in_lo'],r['in_hi'],ni)
    o,wo=normal_nodes(r['out_i'],r['out_lo'],r['out_hi'],no)
    ci=np.cos(np.deg2rad(i))[:,None];co=np.cos(np.deg2rad(o))
    w=(wi[:,None]*wo).ravel()
    k=np.exp(-2*AX)
    a=ci*co;b=np.sqrt((1-ci**2)*(1-co**2))
    pos=(b+a-1).reshape(1,-1);neg=(b-a-1).reshape(1,-1)
    # Stable form of k cosh(k*x*y) I0(k*z) / sinh(k).
    c=[]
    for l in range(0,len(k),48):
        z=k[l:l+48,None]
        aa=(np.exp(z*pos)+np.exp(z*neg))*i0e(z*b.ravel())
        c.append((aa@w)*z[:,0]/(-np.expm1(-2*z[:,0])))
    return np.hstack(c)
def quant(v,p,ps=(.025,.16,.5,.84,.975)):
    ii=np.argsort(v);a=v[ii];w=p[ii];w=w/w.sum()
    return np.interp(ps,np.cumsum(w)-.5*w,a)
def all_giants():
    phot=by(RAW/'transit.csv','pl_name')
    output=[]
    for f in read(C/'published_joint_fits.csv'):
        h=f['host']
        if h in ['HD 39091','HAT-P-11']:continue
        s=phot[h+' b']
        output.append(dict(host=h,in_i=float(s['pl_orbincl']),in_lo=abs(float(s['pl_orbinclerr2'])),
         in_hi=float(s['pl_orbinclerr1']),out_i=float(f['i_deg']),out_lo=float(f['i_deg_minus']),out_hi=float(f['i_deg_plus'])))
    assert len(output)==17
    return output
def interpolate_grid(grid,values,x):
    return np.interp(x,grid,values)
def surfaces(r,c,a,b,mode='linear',nl=12):
    # an even number of slope cells plus zero. The b=0 column is the null.
    if mode=='point':
        ang=np.array([r['abs_lambda']]);w=np.ones(1)
    else:
        u,w=normal_nodes(r['lambda_deg'],r['lambda_lo'],r['lambda_hi'],nl,False)
        ang=abs(wrap(u))
    if mode=='threshold':
        # analytic probability of wrapped |lambda| > 30 using the split quantile distribution
        def cdf(x):
            return ndtr((x-r['lambda_deg'])*Z/(r['lambda_hi'] if x>r['lambda_deg'] else r['lambda_lo']))
        q=sum(cdf(360*t+30)-cdf(360*t-30) for t in range(-3,4))
        z=[0.,1.];w=np.array([q,1-q])
    else:z=(ang-30.)/90.
    v=0
    for xx,ww in zip(z,w):
        v=v+ww*interpolate_grid(AX,c,a[:,None]+xx*b[None,:])
    return np.log(np.maximum(v,1e-290))
def summarize(like,a,b,sd,title,ss,mode='linear',prior='uniform'):
    wa=np.ones(len(a));wa[[0,-1]]*=.5
    if prior=='narrow':wa*=((np.rad2deg(np.exp(a))>=2)&(np.rad2deg(np.exp(a))<=50))
    wa/=wa.sum()
    wb=np.exp(-.5*(b/sd)**2);wb[[0,-1]]*=.5;wb/=wb.sum()
    with np.errstate(divide='ignore'):
        joint=like+np.log(wa[:,None])+np.log(wb)
        z=logsumexp(joint);null=logsumexp(like[:,len(b)//2]+np.log(wa))
    w=np.exp(joint-z);wp=w.sum(0);wp/=wp.sum()
    bq=quant(b,wp)
    aa=a[:,None]+0*b[None,:]
    u=med_tilt(aa-b[None,:]/3) if mode!='threshold' else med_tilt(aa)
    v=med_tilt(aa+2*b[None,:]/3) if mode!='threshold' else med_tilt(aa+b[None,:])
    q1=quant(u.ravel(),w.ravel());q2=quant(v.ravel(),w.ravel())
    dq=quant((v-u).ravel(),w.ravel())
    above=wp[b>1e-10].sum()+.5*wp[abs(b)<1e-10].sum()
    return dict(model=title,n=len(ss),mode=mode,log_width_slope_sd=sd,Pr_broader=above,
       BF_slope_over_null=np.exp(z-null),slope_median=bq[2],slope_lo95=bq[0],slope_hi95=bq[-1],
       low_angle_median=q1[2],low_angle_lo95=q1[0],low_angle_hi95=q1[4],
       high_angle_median=q2[2],high_angle_lo95=q2[0],high_angle_hi95=q2[4],
       median_difference=dq[2],diff_lo95=dq[0],diff_hi95=dq[-1])
def run_pop(samples,curves,prefix='',ng=1,detail=True):
    a=np.linspace(LOW,HIGH,135*ng+1);b=np.linspace(-5.,5.,200*ng+1)
    # anchor log sigma at 30 deg projected obliquity
    xs=lambda r:r['host']
    def grid(mode):return {xs(r):surfaces(r,curves[xs(r)],a,b,mode=mode,nl=12*ng) for r in samples}
    surf=grid('linear')
    rows=[]
    def run(title,ss,sigma=1.,mode='linear',prior='uniform',cache=None):
        d=surf if cache is None else cache
        w=np.sum([d[xs(r)] for r in ss],axis=0)
        out=summarize(w,a,b,sigma,prefix+title,ss,mode,prior)
        rows.append(out)
        print(prefix+title,len(ss),*(round(out[k],4) for k in ('Pr_broader','BF_slope_over_null','median_difference','diff_lo95','diff_hi95')),flush=True)
    p=[r for r in samples if r['planetary']]
    run('planets',p)
    if not detail:return rows
    run('all_mass',samples)
    run('giant_planet_pairs',[r for r in p if not r['benchmark']])
    run('original_giant_hosts',[r for r in samples if not r['benchmark']])
    run('mass_upper_below_13',[r for r in p if r['outer_mass_mj']+r['mass_hi']<13])
    run('prior_quality_planets',[r for r in p if r['was_primary']])
    run('weak_tide_proxy',[r for r in p if r['tide_proxy']=='weak'])
    run('slope_sd_0.5',p,.5);run('slope_sd_1.5',p,1.5)
    run('narrow_width_prior',p,prior='narrow')
    run('point_lambda',p,mode='point',cache=grid('point'))
    binary=grid('threshold')
    run('large_angle_group',p,mode='threshold',cache=binary)
    run('large_angle_group_all',samples,mode='threshold',cache=binary)
    for r in p:
        run('omit_'+r['host'],[t for t in p if t!=r])
    return rows
def node_examples(a):
    # Explicit configurations demonstrating rank non-identification. No planet is
    # assigned a measured node in this exercise.
    p=[r for r in a if r['planetary']]
    ranks=rankdata(col(p,'abs_lambda'))
    records=[]
    for r,k in zip(p,ranks):
        u=float(r['in_i']);v=float(r['out_i'])
        if (v-90.)*(u-90.)<0:u=180-u
        rec=dict(host=r['host'],abs_lambda=r['abs_lambda'],in_i_chosen=u,out_i=v,nominal_lower=abs(u-v))
        for name,J in [('positive',38.+4*(k-1)),('negative',38.+4*(len(p)-k))]:
            ai,ao,ad=np.deg2rad([u,v,J])
            dd=(np.cos(ad)-np.cos(ai)*np.cos(ao))/(np.sin(ai)*np.sin(ao))
            assert abs(dd)<1
            node=np.rad2deg(np.arccos(dd))
            assert abs(actual(u,v,node)-J)<1e-8
            rec.update({name+'_tilt':J,name+'_node_difference':node})
        records.append(rec)
    write('node_examples.csv',records)
def main():
    t=time();a=build_joint();node_examples(a)
    ref=all_giants()
    curves={r['host']:curve(r) for r in ref+[t for t in a if t['benchmark']]}
    print('computed curves',round(time()-t,1),flush=True)
    ll=np.sum([np.log(np.maximum(curves[r['host']],1e-290)) for r in ref],axis=0)
    den=np.exp(ll-ll.max());den[[0,-1]]*=.5
    check=quant(np.rad2deg(np.exp(AX)),den,[.16,.5,.84])
    print('check against 17 systems',check,flush=True)
    out=run_pop(a,curves)
    write('population.csv',out)
    # Double the number of quadrature nodes and the parameter grid resolution.
    alt={r['host']:curve(r,ni=9,no=256) for r in a if r['planetary']}
    fine=run_pop([r for r in a if r['planetary']],alt,'fine_',ng=2,detail=False)[0]
    result=dict(reference_17_sigma_16_50_84=check.tolist(),fine_grid=fine,delta_prob=fine['Pr_broader']-out[0]['Pr_broader'],
                delta_bf=fine['BF_slope_over_null']-out[0]['BF_slope_over_null'])
    (R/'population_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print('elapsed',time()-t,flush=True)
if __name__=='__main__':main()
