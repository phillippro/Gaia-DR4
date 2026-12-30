"""Conditional check on the mass scale of each *stellar* subsystem.

Mann et al. (2019), Table 6, n=5, doi 10.3847/1538-4357/aaf3bc.
Use the measured integrated 2MASS Ks magnitude only once. Predict its
flux as the sum of two components. Do not use the relation for the
separate ultracool companion, or extend it outside the calibration.
"""
from ao_motion import P,J,rd,save,qstats,np,logsumexp
from paired_signal import WIN
from scipy.special import log_ndtr
import os,sys,zlib
COEF=np.array([-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4])
der=np.polynomial.polynomial.polyder(COEF)
def direct(k):
    return J*10.**np.polynomial.polynomial.polyval(k-7.5,COEF)
K=np.linspace(10.5,4.5,30001)
M=direct(K)
assert np.min(np.diff(M))>0.
def invert(m):
    k=np.interp(m,M,K)
    # Approximate the quoted 2% scatter as log-normal and propagate
    # locally. The extra systematic below is common to both components.
    sig=.02/abs(np.log(10.)*np.polynomial.polynomial.polyval(k-7.5,der))
    return k,sig,(m>=M[0])&(m<=M[-1])
def observed(key):
    t=next(r for r in rd(P/'targets.csv')if r['key']==key)
    z=next(r for r in rd(P/'data/field/other/2mass_uncertainty.csv')if r['designation']==t['a_2mass'])
    assert z['cc_flg']=='000'and z['ph_qual']=='AAA'and z['rd_flg']=='222'and z['bl_flg']=='111'
    return float(z['k_m']),float(z['k_msigcom'])
def coordinates(key,total,F,plx,light):
    k,s=observed(key)
    m1=total*(1.-F);m2=total*F
    a,sa,h1=invert(m1);b,sb,h2=invert(m2)
    valid=h1&h2
    r1=10.**(-.4*a);r2=10.**(-.4*b)
    f=r2/(r1+r2);both=-2.5*np.log10(r1+r2)
    dmod=10.-5.*np.log10(plx)
    mag=both+dmod
    ss=s*s+((1.-f)*sa)**2+(f*sb)**2
    ordered=(light-.5)*(F-.5)>=0.
    z=dict(mass=total,frac=F,m1=m1,m2=m2,pi=plx,absolute=k-dmod,
           expected=mag,res=mag-k,sig=np.sqrt(ss),fK=f,dk=b-a)
    return z,valid,ordered
def conditioned(z,valid,ordered,scale=.10,order=False):
    v=z['sig']**2+scale**2
    g=-.5*(np.log(2.*np.pi*v)+z['res']**2/v)
    return np.where(valid&(ordered|~np.bool_(order)),g,-np.inf)
def branches(z,h,o):
    return dict(motion=np.zeros(len(h)),order=np.where(o,0.,-np.inf),domain=np.where(h,0.,-np.inf),
             total=conditioned(z,h,o),stars=conditioned(z,h,o,.10,True),
             broad=conditioned(z,h,o,.3,True),tight=conditioned(z,h,o,.03,True))
def stats(label,base,z,h,o,other=None):
    ref=logsumexp(base);w0=np.exp(base-ref);n=len(base)
    rows=[]
    for name,val in branches(z,h,o).items():
        bw=base+val;good=np.isfinite(bw)
        a=dict(label,choice=name,N=n,used=good.sum(),ess=0.,same=w0@good,
            domain=w0@h,calorder=w0@(o&h),porder=w0@o)
        rows.append(a)
        if not good.any():continue
        ln=logsumexp(bw)
        w=np.exp(bw-ln)
        a.update(norm=ln-np.log(n),delta=ln-ref,ess=1./(w@w),peak=w.max(),ordered=w@o,substellar=w@(np.minimum(z['m1'],z['m2'])<80.),
                supports=w@h,agrees=w@(h&(abs(z['res'])<.2)))
        vals=dict(z,**(other or {}))
        for k,x in vals.items():
            if k in ('expected','res','sig','fK','dk')and (w@h<.99999):continue
            qstats(a,k,x[good],w[good])
    return rows
def source(form):
    return 'rBright' if 'ordered'in form else ('rMass' if form=='common'else 'rPS')
def retrieve(key,form,rep,n):
    if key=='w33':
        from paired_signal import Pair
        from variable_arc import empirical
        a=empirical('a1','leave',1.)[0]
        g=Pair(rep,n,primary=a,src='vrState')
        v,base=g.sky(.15)
        return g.a,g.da,v['ma'],v['pi'],base,g.err
    from host_signal import Joint
    seed=zlib.crc32(f'photometric_{rep}_{key}_{form}'.encode())
    g=Joint(source(form),'h'+key[1:],form,rep,seed,n,'standard',50.)
    p=g.A.r0[:,4]
    return g.a,g.A.d,g.A.d['mass']*(g.a.plx/p)**3,p,g.b0+g.r0,g.error
def test(tag,key,form,rep,n):
    a,d,m,p,b,err=retrieve(key,form,rep,n)
    z,h,o=coordinates(key,m,d['frac'],p,a.L)
    label=dict(tag=tag,key=key,form=form,rep=rep,input_test=err,light=a.L,nominal=a.plx,k=observed(key)[0],ek=observed(key)[1])
    out=stats(label,b,z,h,o,dict(j=d['j'],period=d['h'][:,0],ecc=d['h'][:,1],muE=d['cal'][:,2],muN=d['cal'][:,3]))
    root=WIN/tag;root.mkdir(exist_ok=True)
    save(root/f'mass_{key}_{form}_{rep}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    for r in out:print(r['choice'],r['used'],round(r['ess'],1),r.get('mass50'),r.get('m150'),r.get('m250'),r.get('res50'),flush=True)
if __name__=='__main__':
    tag=sys.argv[1]
    cases=sys.argv[2].split(',')
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cases))
    k,s=cases[j].split('_')
    test(tag,k,s,rep,int(sys.argv[3]))
