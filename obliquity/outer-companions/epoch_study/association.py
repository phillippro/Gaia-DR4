"""Marginalize host-level projected-angle classes. Outcome is a motion flag, not a planet."""
import numpy as np
from scipy.special import expit,ndtr
from scipy.optimize import minimize
from scipy.stats import fisher_exact
from reduce import csvread,write,R
import json,sys

def weighted_q(x,w):
    oo=x.argsort();m=np.cumsum(w[oo])-.5*w[oo]
    return np.interp([.025,.5,.975],m,x[oo])
def posterior(X,y,prob,scales,seed,nsamp=24576):
    """Independent multivariate Student-t importance samples centered on the posterior mode."""
    rng=np.random.default_rng(seed)
    d=len(scales);means=np.zeros(d);means[0]=-2.7
    inv=1/np.square(scales)
    def obj(theta):
        f=X@theta[:-1]
        p0=expit(f);p1=expit(f+theta[-1]);p=np.clip((1-prob)*p0+prob*p1,1e-14,1-1e-14)
        a=(p-y)/(p*(1-p));w=prob*p1*(1-p1)
        gradient=np.r_[X.T@(a*((1-prob)*p0*(1-p0)+w)),a@w]+(theta-means)*inv
        return .5*((theta-means)**2@inv)-np.sum(np.log(np.where(y,p,1-p))),gradient
    opt=minimize(obj,means,jac=True,method='BFGS')
    mode=opt.x;assert np.linalg.norm(obj(mode)[1])<.001
    hess=np.stack([(obj(mode+q)[1]-obj(mode-q)[1])/.0002 for q in np.eye(d)*.0001])
    scale=np.linalg.cholesky(np.linalg.inv(hess))*1.07
    df=9
    U=rng.normal(size=(nsamp,d))/np.sqrt(rng.chisquare(df,nsamp)[:,None]/df)
    vals=mode+U@scale.T
    lw=(df+d)/2*np.log1p((U*U).sum(1)/df)-.5*((vals-means)**2@inv)
    for j in range(0,nsamp,512):
        sl=slice(j,j+512);f=vals[sl,:-1]@X.T
        p=expit(f)*(1-prob)+expit(f+vals[sl,-1:])*prob
        lw[sl]+=np.log(np.maximum(1.e-40,np.where(y,p,1-p))).sum(1)
    w=np.exp(lw-lw.max());w/=w.sum()
    beta=vals[:,-1];lo,mid,hi=np.exp(weighted_q(beta,w))
    ess=1/(w@w)
    assert ess>1000
    return dict(OR=mid,lo95=lo,hi95=hi,prob_higher=w@(beta>0),importance_ESS=round(ess))

def run():
    a=csvread(R/'gaia_hosts.csv')
    eff=csvread(R/'nonannual_efficiency.csv')
    assert len(eff)==len(a)
    for r,v in zip(a,eff):
        assert r['source_id']==v['source_id']
        r['any_eff5']=r['eff5']
        r.update(v)
    get=lambda k:np.array([float(r[k] or 'nan') for r in a])
    angle=get('lambda_deg');err=get('err_deg')
    G=get('G');T=get('teff');ar=get('a_Rstar');mass=get('mass_in_mj');ns=get('Nstar')
    nominal=get('angle_ok')==1
    cut=nominal&(mass<13)&(mass>0)&(G>=6)&(get('blended_warning')==0)
    event=get('nonannual')==1
    meta={r['pl_name']:r for r in csvread('raw/nea.csv')}
    age=np.array([float(meta[r['planet']]['st_age'] or 'nan') for r in a])
    met=np.array([float(meta[r['planet']]['st_met'] or 'nan') for r in a])
    strict={r['host'] for r in csvread(R/'noise_check.csv') if r['nonannual_strict']=='1'}
    out=[]
    def analyze(title,mask=cut,y=event,limit=30,prior=1.5,hard=False,adjust=True,age_met=False):
        i=mask
        diff=abs(angle[i])>limit
        prob=1-sum(ndtr((360*k+limit-angle[i])/err[i])-ndtr((360*k-limit-angle[i])/err[i]) for k in range(-4,5))
        if hard:prob=diff.astype(float)
        m=mass[i];p=get('period_d')[i]
        # Gaussian partial pooling across hot giants, longer-period giants, and smaller planets.
        group=np.select([m<.3,p<10],[0,1],default=2)
        scale=lambda x:(x-np.mean(x))/max(.001,np.std(x))
        if adjust:
            X=np.column_stack([np.ones(i.sum()),np.eye(3)[group],scale(T[i]),scale(np.log(ar[i])),
                  scale(np.log(m)),scale(np.log(get('dist_pc')[i])),scale(get('any_eff5' if title=='include_annual' else 'eff5')[i]),
                  1.*(ns[i]>1),1.*(get('Nplan')[i]>1)])
            scales=[1.5]+[.7]*3+[.75]*5+[1.,1.,prior]
            if age_met:
                X=np.column_stack([X,scale(np.log(age[i])),scale(met[i])])
                scales[-1:]=[.75,.75,prior]
        else:X=np.ones((i.sum(),1));scales=[1.5,prior]
        assert np.isfinite(X).all() and np.isfinite(prob).all()
        tab=np.array([[sum(y[i]&b),sum(~y[i]&b)] for b in [diff,~diff]])
        info=posterior(X,y[i],prob,scales,19283+len(out))
        r=dict(model=title,N=int(i.sum()),larger_angle_N=int(diff.sum()),larger_angle_flags=int(tab[0,0]),
            smaller_angle_N=int((~diff).sum()),smaller_angle_flags=int(tab[1,0]),fisher_p=fisher_exact(tab)[1],**info)
        out.append(r)
        print(title,tab.tolist(),*(round(info[k],3) for k in ('OR','lo95','hi95','prob_higher','importance_ESS')),flush=True)
    analyze('primary')
    analyze('hard_angle_bins',hard=True)
    analyze('unadjusted',adjust=False)
    analyze('angle20',limit=20)
    analyze('angle40',limit=40)
    analyze('precise15',mask=cut&(err<=15))
    analyze('no_known_stellar_companion',mask=cut&(ns==1))
    analyze('weak_tides_proxy',mask=cut&((T>=6250)|(ar>=11)|(mass<.3)))
    analyze('hot_giants',mask=cut&(mass>=.3)&(get('period_d')<10))
    analyze('sensitivity10_above80',mask=cut&(get('eff10')>=.8))
    analyze('include_bright',mask=nominal&(mass<13)&(get('blended_warning')==0))
    analyze('include_annual',y=get('flag')==1)
    analyze('two_noise_gates',y=(get('two_gate_screen')==1)&(get('annual_warning')==0))
    analyze('wider_prior',prior=2.5)
    analyze('single_measured_orbit',mask=cut&(get('multiple_measured')==0))
    analyze('slow_acceleration',y=get('p_slow')<=.01)
    analyze('curvature_only',y=event&(get('curved')==1))
    analyze('stronger_noise',y=np.array([r['host'] in strict for r in a]))
    analyze('adjust_age_metallicity',mask=cut&(age>0)&np.isfinite(met),age_met=True)
    analyze('BH_5percent',y=event&(get('motion_bh_q')<=.05))
    write(R/'association.csv',out)
    control=[];known={r['host'] for r in csvread('../results/shortlist.csv')}
    for j,r in enumerate(a):
        status=[]
        if not nominal[j]:status.append('angle review or imprecise')
        if not 0<mass[j]<13:status.append('inner mass')
        if G[j]<6:status.append('bright')
        if float(r['blended_warning']):status.append('image quality')
        control.append(dict(host=r['host'],source_id=r['source_id'],planet=r['planet'],lambda_deg=r['lambda_deg'],
            err_deg=r['err_deg'],p_above30=r['prob_abs_lambda_gt30'],use=int(cut[j]),reason=' | '.join(status),
            outcome=int(event[j]),motion_flag=r['flag'],annual_warning=r['annual_warning'],curved=r['curved'],
            age_Gyr=age[j],metallicity=met[j],eff5=r['eff5'],eff10=r['eff10'],prior_shortlist=int(r['host'] in known)))
    write(R/'selection.csv',control)
if __name__=='__main__':run()
