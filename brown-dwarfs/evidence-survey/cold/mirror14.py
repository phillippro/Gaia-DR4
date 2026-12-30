"""Identical relative motion at the observed photometric ephemeris.

Draw the amplitude from the common *prior* under the two assignments,
then recompute the velocity integrals. The alternative on B has no
short-period velocity on the primary. The additional B companion in
the simultaneous model has its own mass, orientation, eccentricity
and clock, irrespective of transit host assignment.
"""
from attach14 import *
def test(case,band,power,rep,tag,frame):
    start=monotonic()
    key='w14';d=vf.dataset(key,case);h=build(key,frame)
    n=1<<power
    seed=vf.nums('pairtransit_v2'+case+frame+band+str(rep)+tag)
    rg=np.random.default_rng(seed);u=qmc.Sobol(11,seed=seed).random_base2(power)
    u[u==0.]=2.**-31
    v,distinct,baseline=fromaligned(key,frame,case,rep,n,rg)
    z=v['z'];ref=v['keep']
    shape=rt.timing('main',rep,n,rg)
    # Half-normal K, scale 1 m/s. A circular edge-on orbit has the
    # specified conjunction. The node is unrestricted. Use an identical
    # sky ellipse on B, with the precisely opposite sign.
    K=ndtri(.5*(1.+u[:,0]));node=T*u[:,1]
    orbit=transit(shape,K,np.zeros(n),node)
    z[:,16:]=orbit;z[:,9:16]=orbit;z[:,14]+=np.pi
    s0=max(abs(check.matrix(z[j,9:16])[:2]+check.matrix(orbit[j])[:2]).max()for j in range(10))
    A,q0=sky_ratio(h,z,ref,5)
    M,q1=sky_ratio(h,z,ref,3)
    coh=np.empty(n);diff=0.
    for s in vf.chunks(K):
        r=d.v-vf.rv(d.t,v['x'][s])
        unit=rt.addition(d.t,d.exposure,shape[s],K[s]*0.,K[s]*0.)
        if not s.start:
            cmp=inner_prediction(d,velocities(orbit[:10]))
            diff=np.max(abs(cmp-unit[:10]*K[:10,None]))
        coh[s]=d.loglike(r-unit*K[s,None])-d.loglike(r)
    assert s0<1.e-10 and diff<5.e-7,(s0,diff)
    sat,mass=inner(band,shape,u[:,2:9],50.)
    z[:,9:16]=sat
    L,q2=sky_ratio(h,z,ref,7)
    J0,q3=sky_ratio(h,z,ref,3)
    z[:,14]+=np.pi
    D0,q4=sky_ratio(h,z,ref,7)
    J1,q5=sky_ratio(h,z,ref,3)
    qr=max(q0,q1,q2,q3,q4,q5)
    assert qr<2.e-5
    T1=coh+A;B=np.logaddexp(J0,J1)-np.log(2.)
    AB=coh+np.logaddexp(L,D0)-np.log(2.)
    mA=vf.mphys(shape[:,1],np.zeros(n),K,v['star'])[0]*rt.EARTH
    mB=vf.mphys(shape[:,1],np.zeros(n),K,50./J)[0]*rt.EARTH
    # Joint sky evidence. No photometric host prior or depth penalty.
    terms={'T':T1,'T_rv':coh,'T_sky':A,'mirror':M,'B':B,'TB':AB}
    head=dict(key=key,frame=frame,rv=case,band=band,rep=rep,seed=seed,N=n,ess_base=baseline,unique=distinct,qr=qr,velocity=diff,parity=s0,sec=monotonic()-start)
    out=[]
    for label,x in terms.items():
        w=vf.norm(x)
        r=dict(**head,term=label,logz=vf.logmean(x),ess=1./(w@w),peak=w.max(),split=abs(vf.logmean(x[:n//2])-vf.logmean(x[n//2:])))
        for lab,o in [('K',K),('mA_E',mA),('same_B_E',mB),('mB_J',mass),('ang_uas',1000.*ref[:,1]*orbit[:,3]),('angle_B',ref[:,1]*sat[:,3])]:
            vf.qstats(r,lab,o,w)
        out.append(r)
    folder=vf.OUT/tag;folder.mkdir(exist_ok=True,parents=True);f=key+'_'+case+'_'+band+'_'+frame+'_'+str(rep)+'.csv'
    vf.save(folder/f,out)
    print(f,[(x['term'],round(x['logz'],6),round(x['ess']),round(x['peak'],4))for x in out],diff,qr,monotonic()-start,flush=True)
if __name__=='__main__':
    tag,conf,power=sys.argv[1:4]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'));c=conf.split(',');rep,j=divmod(i,len(c))
    frame,case,band=c[j].split('/')
    test(case,band,int(power),rep,tag,frame)

