"""Sensitivity conditional on a simple geometric precession history.
For each orbit geometry use the previous Gaia recovery bit. Average over
orientation of the inner node and over phase of a cone, then over mass.
"""
from physics import *
from scipy.special import ndtr
from conditional import limit,cdf
def rotate(i,c,z,f):
    # Inner pole [sin i,0,cos i], outer pole [u,v,c].
    u=np.sqrt(1-c*c)*np.cos(z);v=np.sqrt(1-c*c)*np.sin(z)
    a=np.sin(i);b=np.cos(i);dot=a*u+b*c
    t=np.cos(f);q=np.sin(f); r=(1.-t)*dot
    sx=a*t+v*b*q+u*r
    sy=(c*a-u*b)*q+v*r
    sz=b*t-v*a*q+c*r
    assert np.max(abs(sx*sx+sy*sy+sz*sz-1))<1.e-11
    assert np.max(abs(sx*u+sy*v+sz*c-dot))<1.e-11
    return np.arctan2(sy,sx)*180./np.pi,np.hypot(sx,sy),dot
def run():
    data=np.load(HERE/'paired.npz')
    small=np.load(HERE/'small.npz')
    T,S,_=readstars()
    H=by(HERE/'host_limits.csv')
    I=by(RESULT.parent/'raw/transit.csv','pl_name')
    outputs=[]
    for j,h in enumerate(data['host']):
        a=H[h]
        if a['direct_mass_and_vsini']!='1' or a['high_angle']!='1':continue
        i=np.deg2rad(float(I[a['planet']]['pl_orbincl']))
        s=star(T[a['planet']]);M,R,m,pi=s
        pc=float(a['Pmax_day'])
        y=float(a['abs_lambda']);err=float(a['lambda_error'])
        assert err>0
        # For each of 256 independent trial orbits the same orientations and
        # noise are used at all four mass levels. Treat each as a block.
        use=data['valid'][j] & (data['period'][j]>=2**.5) & (data['period'][j]<2**2.5)
        p=data['period'][j,use]*365.25; e=data['ecc'][j,use]
        co=data['cosi'][j,use,None]
        ix=list(small['host']).index(h)
        assert np.array_equal(data['period'][j],small['period'][ix])
        m2=np.concatenate([data['mass'][:4],small['mass'][:3]])[:,None]
        hit=np.vstack([data['hit'][j,:4][:,use],small['hit'][ix,:3][:,use]])
        assert np.all(m2[:,0]==[1.,3.,5.,10.,.1,.3,.55])
        assert len(p)>0 and max(m2.ravel())==10.
        tar=core(s,m2,p,e)
        g,B,C,q,peq,gr=tar
        al=((M+m2*JUP)/M)**(1/3)*(p/pi)**(2/3)
        Lratio=m2/m*np.sqrt((1-e*e)*al)
        hierarchy=(1-e)*al>=5.
        # Lower bound on rotation period from centrifugal breakup.
        Pbr=365.25*np.sqrt((R*RSUN)**3/M)
        rng=np.random.default_rng(57131+j)
        L=128
        z,f=rng.uniform(0.,2.*np.pi,(2,len(p),L))
        lam,si,dot=rotate(i,co,z,f)
        period=pc*si
        lam=abs(lam)
        match=np.exp(-.5*((lam-y)/err)**2)+np.exp(-.5*((lam+y-360.)/err)**2)+np.exp(-.5*((lam+y)/err)**2)
        anylarge=ndtr((lam-30.)/err)+ndtr((-lam-30.)/err)
        eta=eps(tuple(np.asarray(u)[...,None] for u in tar),period)
        enough=Lratio[:,:,None] >= 10*(1+q/period)
        fixed=(eta>=3.) & (period>=Pbr) & hierarchy[:,:,None] & enough
        # Suppress quasi-polar configurations with negligible precession phase
        # coverage on a fiducial timescale of 1 Gyr, in the screening model.
        cycle=g[:,:,None]*365.25e9*abs(dot)
        fixed &= cycle>=1.
        cold=np.exp((abs(dot)-1.)/np.deg2rad(20.)**2)
        eligible=fixed.copy()
        fixed &= (m2[:,:,None]>=1.)
        low=(m2[:,:,None]<1.)
        loggrid=np.isin(m2[:,:,None],[.1,.3,1.,3.,10.])
        low_e=a['ecc_inner_limit']=='0' and 0<=num(a['ecc_inner'])<=.2
        single=bool(int(a['single_no_known_close_planet']))
        scenarios=[('cone',fixed,match),('extended',eligible&loggrid,match),
                   ('subjovian',eligible&low,match),('small_to_one',eligible&(m2[:,:,None]<=1.),match),
                   ('no_two_nearest',fixed & (h not in ['GJ 436','GJ 3090']),match),
                   ('mild_single',fixed & low_e & single,match),
                   ('higher_precision',fixed & (err<=15.),match),('stronger_external',fixed&(eta>=10),match),
                   ('inclined_group',fixed,anylarge),('cold_start',fixed,cold*match),
                   ('rapid_GR',fixed&(gr[:,:,None]>3.),match),
                   ('isolated',fixed & bool(int(a['single_no_known_close_planet'])),match),
                   ('low_mass',fixed & (m2[:,:,None]<=3.),match),
                   ('high_mass',fixed & (m2[:,:,None]>=5.),match),
                   ('half_phases',fixed[:,:,:L//2],match[:,:L//2])]
        for label,regime,weight in scenarios:
            wt=(regime*weight).mean(axis=-1)
            sums=wt.sum(axis=0);n=sums.sum()
            ess=(n*n)/(sums@sums) if n else 0.
            pdet=np.clip((wt*hit).sum()/n,0.,1.) if n else np.nan
            sd=np.linalg.norm((wt*(hit-pdet)).sum(axis=0))/n if n else np.nan
            outputs.append(dict(host=h,scenario=label,abs_lambda=y,lambda_err=err,
               motion_flag=int(a['motion_flag']),valid_orbits=len(p),summed_weight_per_orbit=n/len(p),
               effective_orbits=ess,efficiency=pdet,cluster_se=sd))
    save('cone_hosts.csv',outputs)
    total=[]
    for label in dict.fromkeys(r['scenario'] for r in outputs):
        for min_n in ([16,32,64] if label=='cone' else [32]):
            subset=[r for r in outputs if r['scenario']==label and r['effective_orbits']>=min_n]
            v=np.array([a['efficiency']for a in subset])
            k=sum(a['motion_flag']for a in subset)
            assert np.all((v>=0)&(v<=1))
            st=dict(scenario=label,min_effective_orbits=min_n,hosts=len(subset),
                    observed=k,expected=v.sum(),q95=limit(k,v),cdf_if_every_host=cdf(k,v),
                    host_names=' | '.join(a['host']for a in subset))
            total.append(st)
            print(label,min_n,len(v),k,round(v.sum(),3),round(st['q95'],4),round(st['cdf_if_every_host'],9),flush=True)
    save('cone_summary.csv',total)
    common=[]
    for pair in [('cone','extended'),('cone','subjovian'),('cone','small_to_one'),('cone','low_mass','high_mass')]:
        shared=set.intersection(*[set(r['host'] for r in outputs if r['scenario']==label and r['effective_orbits']>=32)for label in pair])
        for label in pair:
            subset=[r for r in outputs if r['scenario']==label and r['host'] in shared]
            v=np.array([a['efficiency']for a in subset])
            k=sum(a['motion_flag']for a in subset)
            common.append(dict(comparison=' + '.join(pair),scenario=label,hosts=len(subset),observed=k,expected=v.sum(),
                q95=limit(k,v),cdf_if_every_host=cdf(k,v),host_names=' | '.join(a['host']for a in subset)))
            print('matched','+'.join(pair),label,len(v),k,round(v.sum(),3),round(limit(k,v),4),flush=True)
    save('cone_matched.csv',common)
if __name__=='__main__':run()
