"""Sensitivity analysis for a correlation of true spin and orbital plane angles.

The directed stellar angle psi is deprojected using a chosen spin population.
The outer plane angle phi is acute because the sense of the orbit is unresolved.
Spin and outer azimuths are independent, conditional on the inner orbit and tilts.
"""
from common import *
from spin_prior import spin_ratio
from geometry import AX,LOW,HIGH,gl,curve,normal_nodes,quant,summarize
from scipy.special import logsumexp,ndtri
from scipy.stats import spearmanr
from functools import lru_cache
import json,time,sys
A=np.linspace(LOW,HIGH,136)
B=np.linspace(-5.,5.,201)
def spin_weights(r,inner,wt,f,width,nbins=181,resolution=1):
    # Baseline measure is dcos(i_star)/2 times the reported lambda density.
    # Separate the narrow and isotropic components so the concentrated peak
    # is resolved even when a large error is reported for projected lambda.
    axis=np.linspace(0.,180.,nbins)
    wt2=np.zeros((len(inner),nbins))
    def distribute(j,theta,p):
        ix=np.clip(theta.ravel()*(nbins-1)/180,0,nbins-1.000000001)
        a=ix.astype(int);v=ix-a
        wt2[j]+=np.bincount(a,weights=(1-v)*p.ravel(),minlength=nbins)
        wt2[j]+=np.bincount(a+1,weights=v*p.ravel(),minlength=nbins)
    if 'psi_use' in r:
        x,w=normal_nodes(*r['psi_use'],n=100)
        for j,i in enumerate(inner):distribute(j,x,w*wt[j])
        return axis,wt2/wt2.sum()
    la=r['lambda_deg']
    for j,i in enumerate(inner):
        for align,prob in [(True,f),(False,1-f)]:
            if prob==0:continue
            u,wu=gl((56 if align else 112)*resolution)
            v,wv=gl((60 if align else 54)*resolution)
            low,high=(max(0.,i-9*width),min(180.,i+9*width)) if align else (0.,180.)
            theta=np.deg2rad(.5*((high+low)+(high-low)*u))
            pw=wu*np.sin(theta)*np.deg2rad(high-low)/4
            a=np.cos(theta)*np.cos(np.deg2rad(i));b=np.sin(theta)*np.sin(np.deg2rad(i))
            for side in [-1,1]:
                sd=r['lambda_hi' if side>0 else 'lambda_lo']/ndtri(.84)
                assert sd>0
                limits=(0.,9.) if side>0 else (-9.,0.)
                for shift in ([-360,0,360] if align else [0]):
                    lo,hi=limits
                    if align:
                        lo=max(lo,(shift-la-12*width)/sd)
                        hi=min(hi,(shift-la+12*width)/sd)
                    if hi<=lo:continue
                    z=(lo+hi)*.5+(hi-lo)*.5*v
                    pz=wv*(hi-lo)*.5*np.exp(-.5*z*z)/np.sqrt(2*np.pi)
                    c=a[:,None]+b[:,None]*np.cos(np.deg2rad(la+z*sd))
                    p=pw[:,None]*pz[None,:]*(wt[j]*prob)
                    if align:p*=spin_ratio(c,np.deg2rad(width)**-2)
                    distribute(j,np.rad2deg(np.arccos(np.clip(c,-1.,1.))),p)
    if f==0:assert abs(wt2.sum()-1)<1.e-8
    return axis,wt2/wt2.sum()
def curves_by_inner(r,observation,key,ni=3):
    inner,w=normal_nodes(r['in_i'],r['in_lo'],r['in_hi'],ni)
    if observation=='joint':
        vals=[curve(dict(r,in_i=i,in_lo=0.,in_hi=0.),ni=1,no=112) for i in inner]
    else:
        from combine import collect,post_curve
        from detection import selection_curve
        chain=np.vstack(collect(r['host'],(key,))[0])
        inc=np.rad2deg(np.arccos(abs(chain[:,2])))
        values=[v for v in read(R/'orientation_trials.csv') if v['host']==r['host']]
        vals=[];sel=[]
        for i in inner:
            h=dict(r,in_i=i,in_lo=0.,in_hi=0.)
            vals.append(post_curve(h,inc,np.ones(len(inc))))
            sel.append(selection_curve(h,col(values,'abs_cos_i'),col(values,'efficiency')))
        return inner,w,np.vstack(vals),np.vstack(sel)
    return inner,w,np.vstack(vals),None
def surface(ax,w,curve_i):
    # Integrate psi conditionally on each inner inclination while marginalizing
    # the outer node analytically via geometry.curve.
    curves=w.T@curve_i
    v=np.zeros((len(A),len(B)))
    for angle,y in zip(ax,curves):
        if y.max()<=1.e-14:continue
        v+=np.interp(A[:,None]+B[None,:]*((angle-30.)/90.),AX,y)
    return np.log(np.maximum(v,1e-285))
def pair_order(ka,kb):
    # P(phi_b <= phi_a), with cos(phi) on [0,1] for two independent axial
    # Fisher draws. Direct evaluation with exponentials bounded by one.
    p=ka+kb;d=kb-ka
    ratio=np.divide(np.expm1(-abs(d))**2,d,out=np.zeros_like(d),where=d!=0)
    q=ka*(np.expm1(-p)**2/p+np.exp(-2*np.minimum(ka,kb))*ratio)/(np.expm1(-2*ka)*np.expm1(-2*kb))
    return 1.-q
def population_rho(a,b,f,width,n=36):
    # Spearman = 12 E[F(psi) G(phi)] - 3. Integrate over two independent
    # spin draws and compute the plane ordering probability exactly.
    u,w=gl(n);u=(u+1)*.5;w=w*.5
    k=np.deg2rad(width)**-2
    c=np.r_[1+np.log1p(-u*(-np.expm1(-2*k)))/k,1-2*u]
    weights=np.r_[w*f,w*(1-f)]
    angle=np.rad2deg(np.arccos(c))
    F=f*(-np.expm1(k*(c-1)))/(-np.expm1(-2*k))+(1-f)*(1-c)*.5
    ans=[]
    for j in range(0,len(a),40):
        K=np.exp(-2*np.clip(a[j:j+40,None]+b[j:j+40,None]*((angle-30.)/90),LOW,HIGH))
        prob=pair_order(K[:,:,None],K[:,None,:])
        ans.append(12*np.einsum('hij,i,j->h',prob,F*weights,weights)-3)
    return np.concatenate(ans)
@lru_cache(None)
def rank_surface(f,width,n=64,nk=301):
    # Distribute each pole quadrature weight over adjacent log-width nodes.
    # The pairwise ordering reduces to a bilinear form on this grid.
    u,w=gl(n);u=(u+1)*.5;w=w*.5
    k=np.deg2rad(width)**-2
    c=np.r_[1+np.log1p(-u*(-np.expm1(-2*k)))/k,1-2*u]
    weights=np.r_[w*f,w*(1-f)]
    zz=(np.rad2deg(np.arccos(c))-30)/90
    F=f*(-np.expm1(k*(c-1)))/(-np.expm1(-2*k))+(1-f)*(1-c)*.5
    kg=np.exp(-2*np.linspace(LOW,HIGH,nk))
    mat=pair_order(kg[:,None],kg[None,:])
    assert np.max(abs(mat.T+mat-1))<1.e-10
    a,b=np.meshgrid(A,B,indexing='ij');a=a.ravel();b=b.ravel()
    scores=[]
    for j in range(0,len(a),512):
        t=a[j:j+512,None]+b[j:j+512,None]*zz
        ar=np.clip((t-LOW)*(nk-1)/(HIGH-LOW),0,nk-1.00000001)
        ix=ar.astype(int);ex=ar-ix
        ix=ix+nk*np.arange(len(t))[:,None]
        def deposit(imp):
            y=np.bincount(ix.ravel(),weights=((1-ex)*imp).ravel(),minlength=len(t)*nk)
            y+=np.bincount((ix+1).ravel(),weights=(ex*imp).ravel(),minlength=len(t)*nk)
            return y.reshape(len(t),nk)
        values=12*np.sum((deposit(weights*F)@mat)*deposit(weights),axis=1)-3
        scores.append(values)
    v=np.concatenate(scores)
    take=np.arange(0,len(a),267)
    err=max(abs(v[take]-population_rho(a[take],b[take],f,width,n=n)))
    assert err<.0002 and np.max(abs(v))<=1,err
    print('Rank interpolation error',err,flush=True)
    return v
def posterior_ranks(loglike,f,width,sd,fine):
    wa=np.ones(len(A));wa[[0,-1]]=.5
    wb=np.exp(-.5*(B/sd)**2);wb[[0,-1]]*=.5
    prior=wa[:,None]*wb
    post=loglike+np.log(prior)
    mass=np.exp(post.ravel()-logsumexp(post))
    rho=rank_surface(f,width,96,451) if fine else rank_surface(f,width)
    q=quant(rho,mass)
    base=quant(rho,prior.ravel())
    return dict(population_rho025=q[0],population_rho16=q[1],population_rho50=q[2],
        population_rho84=q[3],population_rho975=q[4],prior_rho025=base[0],prior_rho50=base[2],
        prior_rho975=base[4],posterior_rho_gt03=mass[rho>.3].sum(),prior_rho_gt03=prior.ravel()[rho>.3].sum()/prior.sum())
def validate(f,w):
    # The analytic rank formula is also checked against direct pairs of angles.
    a=np.array([-1.5,-1.5,-1.5,-.75]);b=np.array([0.,1.,-1.,.4])
    reference=population_rho(a,b,f,w,64)
    assert abs(reference[0])<1.e-5
    approx=population_rho(a,b,f,w)
    assert np.max(abs(approx-reference))<.003
    rng=np.random.default_rng(12)
    n=120000
    u=rng.random(n);k=np.deg2rad(w)**-2
    c=np.where(rng.random(n)<f,1+np.log1p(u*np.expm1(-2*k))/k,1-2*u)
    psi=np.rad2deg(np.arccos(c));draws=[]
    for alpha,beta in zip(a,b):
        kap=np.exp(-2*np.clip(alpha+beta*(psi-30)/90,LOW,HIGH))
        cv=1.+np.log1p(rng.random(n)*np.expm1(-2*kap))/kap
        draws.append(spearmanr(psi,np.arccos(abs(cv)))[0])
    assert max(abs(reference-draws))<.012,(reference,draws)
    print('Analytic ranks',reference,' simulated',draws,flush=True)
def run(observation='joint',key='refined'):
    cal=json.loads((R/'spin_calibration.json').read_text())['working']
    f0,sw=cal['f_ML'],cal['sigma_ML_deg']
    if observation=='joint':
        validate(f0,sw)
        validate(0.,10.)
        rs=build_joint();p=[r for r in rs if r['planetary']]
    else:
        rs=[r for r in build_gaia() if r['was_primary']];p=rs
    start=time.time()
    curves={r['host']:curves_by_inner(r,observation,key) for r in rs}
    print('Curves',len(curves),time.time()-start,flush=True)
    host_table=[];out=[];pre='spin_'+observation
    cache={}
    def surface_lookup(r,f,width,fine):
        h=r['host'];i,w,cs,sel=curves[h]
        token=(h,f,width,r.get('psi_use',''),fine,r['lambda_deg'])
        if token not in cache:
            ax,wt=spin_weights(r,i,w,f,width,nbins=361 if fine else 181,resolution=2 if fine else 1)
            if (f,width)==(f0,sw) and not fine and 'psi_use' not in r:
                t=quant(ax,wt.sum(0),[.16,.5,.84])
                host_table.append(dict(host=h,abs_lambda=r['abs_lambda'],model_psi16=t[0],model_psi50=t[1],model_psi84=t[2],
                    note='spin model and projected angle only, no orbital tilt data'))
            cache[token]=(surface(ax,wt,cs),surface(ax,wt,sel) if sel is not None else 0.)
        return cache[token]
    def fit(title,ss,f=f0,width=sw,adjust=False,sd=1.,fine=False):
        matrices=[surface_lookup(r,f,width,fine) for r in ss]
        ll=sum(a-(b if adjust else 0) for a,b in matrices)
        out1=summarize(ll,A,B,sd,title,ss,mode='true_psi')
        rank=posterior_ranks(ll,f,width,sd,fine)
        q=dict(sample=observation,variant=title,n=len(ss),aligned_fraction=f,aligned_scale_deg=width,adjustment=int(adjust),
          **rank,**{k:v for k,v in out1.items() if k not in ['n','model']})
        out.append(q)
        print(title,*(round(q[k],4)for k in ['Pr_broader','BF_slope_over_null','population_rho025','population_rho50','population_rho975']),round(time.time()-start,1),flush=True)
        write(pre+'.csv',out)
    fit('working',p)
    write(pre+'_conditional.csv',host_table)
    if observation=='joint':
        fit('all_mass',rs)
        fit('no_benchmarks',[r for r in p if not r['benchmark']])
        fit('omit_HAT-P-11',[r for r in p if r['host']!='HAT-P-11'])
        fit('omit_pi_Men',[r for r in p if r['host']!='HD 39091'])
        vals=by(R/'true_spin_angles.csv')
        def substitute(hs):
            return [dict(t,psi_use=tuple(float(vals[t['host']][z]) for z in ['psi','psi_lo','psi_hi'])) if t['host'] in hs else t for t in p]
        fit('replace_two_psi',substitute(['HD 39091','HAT-P-11']))
        fit('replace_three_psi',substitute(vals))
        fit('slope_sd_0.5',p,sd=.5)
        fit('slope_sd_1.5',p,sd=1.5)
        fit('isotropic',p,f=0.,width=10.)
        fit('wide_core',p,f=.65,width=15.)
        fit('finer_numerics',p,fine=True)
        assert abs(out[0]['Pr_broader']-out[-1]['Pr_broader'])<.01
        assert abs(out[0]['population_rho50']-out[-1]['population_rho50'])<.04
    else:
        fit('selection_scenario',p,adjust=True)
        psi={r['host']:r for r in read(R/'astro_psi_sources.csv') if int(r['selected'])}
        updated=[dict(r,psi_use=tuple(float(psi[r['host']][v]) for v in ['psi','psi_lo','psi_hi'])) if r['host'] in psi else r for r in p]
        fit('replace_six_psi',updated)
        fit('six_psi_only',[r for r in updated if 'psi_use' in r])
        fit('no_stellar_multiples',[r for r in p if r['stars']==1])
        fit('giant_inners',[r for r in p if r['in_mass_mj']>=.3])
        fit('isotropic',p,f=0.,width=10.)
        fit('wide_core',p,f=.65,width=15.)
        fit('omit_HAT-P-11',[r for r in p if r['host']!='HAT-P-11'])
        fit('omit_overlap',[r for r in p if r['host'] not in {v['host'] for v in build_joint()}])
if __name__=='__main__':
    run(*sys.argv[1:])
