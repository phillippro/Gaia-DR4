"""One likelihood for HIP 66074 (Gaia-3), its planet and the outer binary.

Use independent posteriors for the stellar RV elements and the coeval
orbit within B as proposals. Refit the linear astrometry at each draw.
The sky mirror moves the B photocentre at Gaia wavelengths by the opposite
vector. It is only a localization control. A's measured velocities can only
be predicted by placing the planet around A.
"""
from hipcal import *
import joint21 as j21
from scipy.special import ndtri
from scipy.stats import qmc
from scipy.linalg import solve_triangular
from scipy.special import logsumexp
from itertools import product
FOLDER=HERE/'epochs21';STORE=FULL.parent/'epochs21'
def velocity_data(k):
    # Use the same validity, method and SB2 cuts as paired/likelihood.py.
    r,sites=ll.velocities(k,set())
    assert sites==['Gaia']and len(r)>1
    t,y,s,_=r.T
    return (t*(1.-j21.L_B)+j21.JREF-j21.V0,(y-np.median(y))*1000.,s*1000.)
def pred_rv(times,p):
    n=p.shape[0]
    return np.vstack([j21.choose(times,p[i:i+2048])for i in range(0,n,2048)])
def rvs(p,k='w21',n=26):
    t,y,s=velocity_data(k)
    v=pred_rv(t,p)
    # Separate gamma (m/s), integrated analytically with a flat prior.
    # Marginalize additional white noise log-uniform 10-2000 m/s.
    def integ(res,r):
        x,w=np.polynomial.legendre.leggauss(r)
        jit=10.*200.**((1.+x)*.5);v=(s[None,:]**2+jit[:,None]**2)**-1
        a=.5*np.log(v).sum(1)-.5*np.log(v.sum(1))-.5*(len(t)-1.)*np.log(T)
        D=(res**2)@v.T-((res@v.T)**2)/v.sum(1)
        return logsumexp(a+np.log(.5*w)-.5*D,axis=1)
    resid=y[None,:]-v
    val=integ(resid,n)
    zero=integ(y[None,:],n)[0]
    small=np.vstack((resid[:20],y))
    err=max(abs(integ(small,n)-integ(small,2*n)))
    assert err<.0005,err
    return val-zero,dict(jitter_err=err,gRVS=len(y),gaia_const=zero,rv_rms=v.std(axis=1).mean())
def proposed(c,r,clock,V):
    # Original physical draws are independent of the HIP 66074 velocities.
    # Radial samples have already integrated their nuisance scale parameter.
    ref='std';k='w21'
    if c in ('span','noPS'):ref=c
    obj=Photo(k,ref)
    if c=='native':file=FULL/(filename(k,'std',r%6)+'.npz')
    else:file=FULL.parent/'radial'/(filename(k,ref,r%(6 if ref=='std'else 4))+'.npz')
    with np.load(file)as f:
        wt=f['w'].cumsum();ix=np.searchsorted(wt/wt[-1],V[:,1])
        U=f['U'][ix];L=f['LL'][ix]
    with np.load(j21.SAVE/f'independent_{r%8}.npz')as t:
        p=t[clock];p=p[(V[:,0]*len(p)).astype(int)]
    zz=max(abs(obj.eval(x)-z)for x,z in zip(U[:30],L[:30]));assert zz<1.e-7
    return obj,ix,U,L,p,zz
def satellites(z,m,fast=False):
    P=.5*80.**z[:,0] if fast else 10.*30.**z[:,0];frac=.001*100.**z[:,1];mp=m*frac
    total=m+mp;L=np.cbrt((P/Y)**2*total/J)
    lim=np.minimum(.7,1.-3.*RJ/L) if fast else np.full(len(m),.8)
    assert np.min(lim)>0.
    return np.c_[P,lim*z[:,2],z[:,3]-.5,L*mp/total,2.*z[:,4]-1.,T*z[:,5],T*z[:,6]],mp,L
def compare(obj,U,L,A,B,m):
    n=len(U);h=obj.h
    delta={k:np.empty(n)for k in ('ref','planet','mirror','moon','both')}
    ret={k:np.empty(n)for k in ('plx','guard','bG','m1','m2','period','outer_e','q')}
    qr=[];parity=0.
    for i,x in enumerate(U):
        h.model=0
        obj.planet_mass=0.
        assert obj.decode(x)
        m1,m2=obj.r[1:3];beta=obj.beta[0]
        assert 1.-beta>0.
        def save(tag):
            delta[tag][i]=obj.calc()+obj.light-L[i]
            if i<2:qr.append(obj.inspect(x))
        save('ref')
        h.u[14:21]=A[i];h.model=1;save('planet')
        ret['plx'][i]=h.o[16]
        # Flip the actual apparent signal at G, including dilution in B.
        h.model=2;h.u[21:28]=A[i];h.u[24]/=1.-beta;h.u[26]+=np.pi
        save('mirror')
        if i<40:
            a=check.matrix(A[i]);b=check.matrix(h.u[21:28])*(1.-beta)
            parity=max(parity,np.max(abs(a[:2]+b[:2])))
        h.u[21:28]=B[i]
        obj.planet_mass=m[i];obj.decode(x)
        save('moon')
        h.model=3;save('both')
        ret['bG'][i]=beta;ret['m1'][i]=m1;ret['m2'][i]=m2
        ret['period'][i]=obj.th[0];ret['outer_e'][i]=obj.th[1]
        ret['q'][i]=m[i]/m1
        apo=(m1+m[i])*B[i,3]/m[i]*(1.+B[i,1])
        ret['guard'][i]=obj.th[3]*(1.-obj.th[1])/apo
    assert max(qr)<2.e-5 and parity<1.e-10
    return delta,ret,dict(parity=parity,qr=max(qr))
def run(tag,power,r,frame,opt,clock):
    start=time.time();name=f'{tag}_{frame}_{opt}_{clock}_{r}'
    seed=nam(f'HIP66074_coeval_{opt}_{clock}_{r}_{power}')
    z=qmc.Sobol(12,seed=seed).random_base2(power);n=len(z)
    obj,ix,U,L,p,chk=proposed(opt,r,clock,z)
    h=obj.h;joint_photo(obj,frame)
    c=2.*z[:,2]-1.;node=T*z[:,3];Ms=.705+.025*ndtri(z[:,4])
    A=j21.orbitv(p,c,node)
    M=minimum(Ms,A[:,3],np.ones(n),p[:,0])
    rv_err=j21.checkvel(A[:40],p[:40])
    m1=40.+(obj.scene.top-40.)*U[:,9]
    B,mp,a=satellites(z[:,5:],m1,'Short'in tag)
    dx,m,checks=compare(obj,U,L,A,B,mp)
    if frame=='none':assert max(abs(dx['ref']))<1.e-6
    gaia,check_gaia=rvs(p);checks.update(check_gaia)
    q=dict(M=M,ci=c,alpha=m['plx']*A[:,3],i_north=np.degrees(np.arccos(-c)),tilt=np.degrees(np.arccos(abs(c))),
           Bmass=mp,Balpha=m['plx']*B[:,3]*(1.-m['bG']),PB=B[:,0],P=p[:,0],e=p[:,1],K=p[:,4],**m)
    assert np.max(abs(m['m1']-m1))<1.e-10
    rows=[]
    for prior,tilt in [('isotropic',np.zeros(n)),('uniform_i',np.log(2./np.pi)-.5*np.log1p(-c*c))]:
        norm=logsumexp(tilt)
        for add,extra in [('omit',0.),('RVS',gaia)]:
            for k,dl in dx.items():
                base=dx['planet'] if k=='both'else dx['ref']
                for guard in ([0,5,8]if k in ('moon','both') else [0]):
                    good=m['guard']>=guard
                    y=np.where(good,dl+tilt+extra,-np.inf);ell=logsumexp(y);wt=np.exp(y-ell)
                    ow=np.bincount(ix,weights=wt)
                    # Apply exactly the same trial geometry to the no-motion
                    # reference. Report the conditional comparison rather
                    # than treating the acceptance rate as orbital evidence.
                    same=logsumexp(np.where(good,base+tilt+extra,-np.inf))
                    row=dict(tag=tag,frame=frame,variant=opt,clock=clock,rep=r,n=n,seed=seed,prior=prior,rv=add,mask=k,guard_min=guard,
                             nhip=getattr(h,'hip_n',0),nA=sum(h.data[:h.nGaia,7]==0),nB=sum(h.data[:h.nGaia,7]==1),nPhot=(len(h.catalog)if hasattr(h,'catalog')else 0),
                             lo=.5 if 'Short'in tag else 10.,hi=40. if 'Short'in tag else 300.,
                             paired=ell-same,restricted_ref=same-norm,logint=ell-norm,ess=1./(wt@wt),peak=wt.max(),essouter=1./(ow@ow),maxouter=ow.max(),
                             half=abs(logsumexp(y[:n//2])-logsumexp(y[n//2:])),pass_rate=good.mean(),replay=chk,rv_check=rv_err,**checks)
                    if add=='RVS'and (guard==0 or k=='both'and guard==5):
                        for nm in ('M','alpha','tilt','i_north','Bmass','Balpha','PB','P','e','K','plx','period','m1','m2'):
                            qstats(row,nm,wt,q[nm])
                        row['above1']=wt@(M>1.);row['above3']=wt@(M>3.)
                        row['above13']=wt@(M>13.);row['pole']=wt@(q['tilt']<15.)
                        row['Bover1']=wt@(mp>1.);row['Bover5']=wt@(mp>5.)
                    rows.append(row)
    FOLDER.mkdir(exist_ok=True);STORE.mkdir(exist_ok=True)
    if tag in ('heFull','heTest','heShort'):
        np.savez(STORE/(name+'.npz'),A=A,B=B,p=p,gaia=gaia,ix=ix,**dx,**q)
    write(FOLDER/(name+'.csv'),rows)
    a={x['mask']:x['logint'] for x in rows if x['rv']=='RVS'and x['prior']=='isotropic'and not x['guard_min']}
    print(name,'elapsed',time.time()-start,checks,'logdelta',{k:v-a['ref']for k,v in a.items()},flush=True)
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    tag,pow2,frames,origin,clock,first=sys.argv[1:7]
    cases=list(product(frames.split(','),origin.split(','),clock.split(',')))
    r,i=divmod(idx,len(cases))
    run(tag,int(pow2),r+int(first),*cases[i])
if __name__=='__main__':main()
