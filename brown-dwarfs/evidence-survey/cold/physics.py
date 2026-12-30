"""Posterior mixtures, wide-orbit screen, dilution and imaging predictions.

No catalogue motion (target or companion) is counted again as astrometry.
The test of binding is only a necessary sky-plane test at the assumed masses.
"""
from baseline import *
from scipy.stats import qmc
from collections import defaultdict
PRED=HERE/'physical'
KEYS=('w04','w09','w12','w21')
def shape(t,p,e,ep):
    M=T*((t-ep)/p+.5-((t-ep)/p+.5)//1.-.5)
    x=M+.85*np.copysign(e,M)
    for _ in range(20):
        v=(x-e*np.sin(x)-M)/(1-e*np.cos(x));x-=v
        if np.max(abs(v))<1.e-13:break
    assert np.max(abs(x-e*np.sin(x)-M))<1.e-10
    return np.c_[np.cos(x)-e,np.sqrt(1.-e**2)*np.sin(x)]
def relatives(orbit,M0,beta):
    alpha=orbit['Balpha'];pi=orbit['pi'];P=orbit['BP']
    # Solve the mass-luminous flux difference on the normal branch,
    # where the fainter object's light fraction is below its mass fraction.
    low=np.full(len(P),M0*beta/(1.-beta))
    high=np.full(len(P),1.e6)
    s=M0/J*(P/Y)**2
    def residual(m):return pi*np.cbrt(s*(1.+m/M0))*(m/(m+M0)-beta)-alpha
    assert np.min(residual(high))>0.
    for _ in range(50):
        mid=.5*(high+low)
        ok=residual(mid)>0.
        high=np.where(ok,mid,high);low=np.where(ok,low,mid)
    m=.5*(high+low)
    assert np.max(abs(residual(m)))<1.e-5
    return m,alpha/(m/(m+M0)-beta)
def load_base(c,m):
    h=Plates(c,m)
    paths=sorted(ROOT.glob(c+'_'+str(m)+'_?.npz'))
    assert len(paths)>=2,(c,m,paths)
    fields=['coeff','pi','jitA','jitB','Z']
    for j in h.members:
        fields+=['AB'[j]+x for x in ('P','e','epoch','alpha','i','mass','f','au','K')]
        if j:fields+=['Bm'+str(mass)for mass in (13,30,50,80)]
    blocks=defaultdict(list);ln=[]
    for p in paths:
        with np.load(p)as raw:
            ln.append(float(raw['logz']))
            for f in fields:blocks[f].append(raw[f])
    data={f:np.concatenate(z,axis=0) for f,z in blocks.items()}
    assert len(data['pi'])==16384*len(paths)
    return h,data,ln
def load_bend(c):
    h=Plates(c,0)
    u,w=np.polynomial.legendre.leggauss(142)
    U=np.column_stack([q.ravel()for q in np.meshgrid((1.+u)*.5,(1.+u)*.5)])
    y=np.array([h.eval(u)for u in U])
    ln=y+np.log(np.outer(w,w).ravel()*.25)
    L=logsumexp(ln)
    rng=np.random.default_rng(nam(c+'_polynomials'))
    obs,idx,X,p,Z=h.samples(U,np.exp(ln-L),rng,32768)
    return h,dict(coeff=X,Z=Z,**obs),[L]
def physical(h,a):
    x=a['coeff'];co=h.corr
    # RV perspective in the original model multiplies the fixed
    # relative-position term by d(t). The remaining two coefficients
    # measure the physical differential tangent-plane space motion.
    a['pmx']=x[:,38]+co[5];a['pmy']=x[:,40]+co[7]
    a['deltaPi']=x[:,62]*(2. if 'free'in h.tags else .20)
    a['vel']=4.74047*np.hypot(a['pmx'],a['pmy'])/a['pi']
    a['proj']=np.hypot(x[:,37]+co[4],x[:,39]+co[6])/a['pi']
    M1,M2=h.meta[2:4]
    total=M1+M2
    a['escape']=42.1219*np.sqrt(total/a['proj'])
    a['ratio']=a['vel']/a['escape']
    mass=a.get('Bmass',0.)/J
    a['added']=a['ratio']*np.sqrt(total/(total+mass))
    a['accA']=np.hypot(x[:,41],x[:,42]);a['accB']=np.hypot(x[:,43],x[:,44])
    a['minTotal']=a['vel']**2*a['proj']/42.1219**2
    for j in h.members:
        s='AB'[j];a[s+'inc']=180.-a[s+'i']
    if h.mask&2:
        a['func']=(a['Balpha']/a['pi'])**3*(Y/a['BP'])**2*J
        a['critical']=np.sqrt(13.**3/a['func'])-13.
        # Conditional primary mass at which a dark secondary has m=13 Mj.
def profile(h,a,w,ln,law):
    q=dict(key=h.key,case=h.name,m=h.mask,n=len(w),law=law,nrep=len(ln),ln0=logsumexp(ln)-np.log(len(ln)),
        rangeZ=np.ptp(ln),ess=np.sum(w)**2/np.sum(w**2) if max(w)>0 else 0.,meanW=np.mean(w))
    if q['meanW']==0.:return q
    q['lnZ']=q['ln0']+np.log(q['meanW'])
    w=w/w.sum()
    q['bound']=np.sum(w*(a['ratio']<1.))
    q['boundExtra']=np.sum(w*(a['added']<1.))
    for col,v in a.items():
        if v.ndim!=1 or col in ('Bi','Ai'):continue
        qstats(q,col,w,v)
    if h.mask&2:
        q['frac_below_10']=np.sum(w*(a['Bf']<.1))
        q['frac_below_30']=np.sum(w*(a['Bf']<.3))
        q['Pshort']=np.sum(w*(a['BP']<2200.))
        q['Plong']=np.sum(w*(a['BP']>5000.))
        for v in ('Bmass','Bm13','Bm30','Bm50','Bm80'):
            q[v+'below13']=np.sum(w*(a[v]<13.))
            q[v+'below1']=np.sum(w*(a[v]<1.))
    return q
def weights(h,a):
    # Apply an identical proper-motion prior regardless of the
    # component assigned the internal orbit. The velocity scale is
    # fixed by the fiducial wide pair. It never uses a fitted mass.
    g=systems[h.key];R=float(g['escape_at_proj_kms'])*float(g['plx_A'])/4.74047
    r=np.hypot(a['pmx'],a['pmy'])/R
    return {'flat':np.ones(len(r)),'disk':(r<=1.)/(np.pi*R**2),
            'gauss':np.exp(-2.*r*r)/(.5*np.pi*R**2),
            'narrow':np.exp(-8.*r*r)/(.125*np.pi*R**2)}
def process(c,m):
    h,a,ln=load_base(c,m) if m else load_bend(c)
    physical(h,a)
    W=weights(h,a)
    rows=[profile(h,a,w,ln,law)for law,w in W.items()]
    print(c,m,round(ln[0],3),rows[0]['vel50'],rows[0]['escape50'],rows[0]['bound'],rows[0].get('Bmass50'),flush=True)
    return rows
def get_cases(variant,k):
    c=k+'-fine-deltaPi'
    if variant in ('base','ps','tm','wise'):
        c+={'base':'','ps':'-ps','tm':'-ps-tm','wise':'-ps-tm-wise'}[variant]
        return [(c,2)]+[(c+q,0)for q in ('','-bend-low','-bend','-bend-high','-bend-jerk-low','-bend-jerk','-bend-jerk-high')]
    if variant=='var':
        return [(c+'-ps-'+s,2)for s in ('ind-free','red','angleB','strict','loosePS','span-diffuse')]+[(k+'-deltaPi-ps-floor20',2)]
    if variant=='col':
        return [(c+'-ps-tm-'+s,2)for s in ('tmRaw','halfIR-halfPS','noIR','largerPS','span-diffuse')]
    return [(c+'-'+variant,2)]
def main():
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    k=KEYS[idx%len(KEYS)];v=sys.argv[1].split(',')[idx//len(KEYS)]
    PRED.mkdir(exist_ok=True)
    rows=[]
    for c,m in get_cases(v,k):rows+=process(c,m)
    write(PRED/f'wide_{k}_{v}.csv',rows)
if __name__=='__main__':main()
