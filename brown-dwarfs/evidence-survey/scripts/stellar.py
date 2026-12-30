"""Gl 229 A. Keep the full Hipparcos, Gaia and imaging likelihood.

Nested A/none comparisons under (i) the survey extraction, (ii) LBL in
place of the same observations, and (iii) LBL plus 14 ESPRESSO & 10 Lick
nights. Include linear FWHM and/or harmonic nuisance terms with proper
normal priors. In rotation controls, use the damped-cosine covariance
trained on LBL line widths alone ('r', deliberately kept as a boundary
sensitivity check) or using a 28.9 d spin and 60 d decay ('s'). These are alternatives, never factors.
"""
import os
os.environ['BD_LINKS']='activity'
from gl_anchors import *
from pathlib import Path
import csv
G=D/'gl229'
lib.set_activity.argtypes=[ptr,ptr,ct.c_int];lib.set_activity.restype=None
lib.by_instrument.argtypes=[ptr,ptr,ptr,ptr];lib.by_instrument.restype=dbl
def table(name):
    with (G/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def prepare(vel,drop='',epoch=''):
    d=config(K)
    orig=d['ins'][d['ii']]
    old=(vel in ('survey','previous'))
    use=np.array([not k.startswith('HARPS') for k in orig])
    ground=[(ins,t,y,e,0.) for ins,t,y,e in zip(orig[use],d['tr'][use],d['yr'][use],d['er'][use])]
    info={k:(j,p) for k,j,p in zip(d['ins'],d['j0'],d['jprior'])}
    keys=['HARPS' if old else 'LBL']
    if vel in ('all','previous','espresso'):keys.append('ESPRESSO')
    if vel in ('all','previous'):keys.append('LICK')
    for x in table('stellar_bins'):
        inst=x['inst']
        if not inst.startswith(tuple(keys)):continue
        ins=inst.replace('LBL','HARPS')
        if ins.startswith('ESPRESSO'):info[ins]=(2.,3.)
        if ins.startswith('LICK'):info[ins]=(12.,12.)
        ground.append((ins,*[float(x[k]) for k in ('t','y','e','FWHM')]))
    if drop:ground=[z for z in ground if not z[0].startswith(drop)]
    if epoch=='current':ground=[z for z in ground if z[0] not in ('HARPSpre','HARPSpost') or z[1]>55700.]
    if epoch=='early':ground=[z for z in ground if z[0] not in ('HARPSpre','HARPSpost') or z[1]<=55700.]
    ground.sort()
    inst=np.array([z[0] for z in ground])
    ins,ii=np.unique(inst,return_inverse=True)
    y=np.array([z[1:] for z in ground]).T
    d.update(tr=y[0].copy(),yr=y[1].copy(),er=y[2].copy(),fwhm=y[3].copy(),ins=ins,ii=ii,
             j0=np.array([info[k][0] for k in ins]),jprior=np.array([info[k][1] for k in ins]))
    if vel=='survey' and not drop and not epoch:
        b=config(K)
        for k in ('tr','yr','er','j0','ii','jprior'):
            np.testing.assert_allclose(d[k],b[k],rtol=0,atol=1.e-8)
    return d
def params(d,features,spin=None):
    labels=d['ins'][d['ii']]
    act=np.zeros((len(labels),12))
    if spin is None:
        if 's' in features:spin=(28.9,60.)
        else:
            k=table('spin')[-1]
            spin=(float(k['rotation_q50']),float(k['tau_q50']))
    for ins in d['ins']:
        sel=labels==ins;t=d['tr'][sel];u=d['fwhm'][sel]
        dt=np.r_[0.,np.diff(t)]
        harps=ins.startswith('HARPS')
        rotation=('r' in features or 's' in features) and ins!='Gaia'
        T=spin[1] if rotation else 10.
        a=np.exp(-dt/T);p=dt*2.*np.pi/spin[0] if rotation else np.zeros_like(t)
        act[sel,:3]=np.c_[a*np.cos(p),a*np.sin(p),a*a]
        cols=[]
        if harps:
            if 'w' in features:cols.append(2.*(u-u.mean())/np.std(u))
            # For annual effects each spectrograph era has independent
            # harmonics. Including Y/3 explicitly tests the candidate alias.
            for j in ([1,2,3] if 'a' in features else [3] if 't' in features else []):
                phi=2.*np.pi*(t-51544.5)*j/365.25636
                cols.extend([1.5*np.cos(phi),1.5*np.sin(phi)])
        if cols:
            act[sel,3]=len(cols);act[sel,4:4+len(cols)]=np.column_stack(cols)
    assert np.isfinite(act).all()
    d['act']=act;d['features']=features;d['spin']=spin
class Stellar(Model):
    def __init__(self,k,drop=None,data=None):
        super().__init__(k,drop=drop,data=data)
        if 'act' in self.d:
            self.set(self.d['act'])
    def set(self,a):
        y=np.ascontiguousarray(a,dtype=float)
        assert y.shape==(self.nr,12)
        lib.set_activity(self.ptr,addr(y),self.nr)
        self.d['act']=y
    def R(self,s):
        d=self.d
        C=np.zeros((self.nr,self.nr))
        for j,name in enumerate(d['ins']):
            z=d['ii']==j
            t=d['tr'][z];dt=t[:,None]-t
            active=any(k in d['features'] for k in ('r','s')) and name!='Gaia'
            P,T=d['spin'] if active else (np.inf,10.)
            L=s[6+j]**2*np.exp(-abs(dt)/T)*np.cos(2.*np.pi*dt/P)*s[3]
            cols=d['act'][z,4:]
            C[np.ix_(z,z)]=L+cols@cols.T+np.diag(d['er'][z]**2+(1.-s[3])*s[6+j]**2)
        return C
    def covariance(self,s):
        C=super().covariance(s)
        C[self.rcol,self.rcol]=self.R(s)
        return C
    def terms(self,z,s):
        z=np.ascontiguousarray(z);s=np.ascontiguousarray(s);out=np.zeros((self.nj,2))
        q=lib.by_instrument(self.ptr,addr(z),addr(s),addr(out))
        np.testing.assert_allclose(q,out[:,0].sum(),rtol=1.e-10)
        return out
def settings():
    return [
      ('survey','','',''),('lbl','','',''),('all','','',''),('espresso','','',''),('previous','','',''),
      ('all','w','',''),('survey','w','',''),('all','r','',''),('all','rw','',''),('survey','rw','',''),
      ('all','t','',''),('all','wa','',''),('all','rwa','',''),('survey','rwa','',''),
      ('all','r','HARPS',''),('all','','HARPS',''),('all','rw','HARPSpre',''),('all','rw','HARPSpost',''),
      ('all','rw','ESPRESSO',''),('all','rw','PFS',''),('all','rw','KECK',''),
      ('all','rw','','current'),('all','rw','','early'),('all','rw','APF',''),
      ('all','s','',''),('all','sw','',''),('all','swa','',''),('survey','sw','',''),
      ('all','s','HARPS',''),('all','sw','HARPSpre',''),('all','sw','HARPSpost','')]
def choose(i,spin=None):
    vel,noise,drop,epoch=settings()[i]
    d=prepare(vel,drop,epoch)
    params(d,noise,spin)
    return d
def probes():
    out=[]
    rng=np.random.default_rng(703010)
    for i,meaning in enumerate(settings()):
        d=choose(i)
        m=Stellar(K,data=d)
        regular=Model(K,data=d)
        p=Anchors(m,'A',1.,'c_none_main')
        test=p.verify()
        a,x=p.batch(rng.uniform(.3,.7,(8,p.dim)),True)
        errs=[];same=[];v=[];rr=[];rel=[];net=[]
        for z in x[np.flatnonzero(np.isfinite(a))[:3]]:
            x0=z[:16];s=z[16:]
            mu=m.predict(x0,'A')[0];terms=m.terms(mu[m.rcol],s)
            score,meta=m.score(x0,'A',s)
            v.append(max(abs(terms.sum(0)-meta[[16,19]])))
            # Separate the new RV channel from astrometric roundoff
            # in the projection of the absolute coordinate offsets.
            C=m.R(s)
            for jj,ins in enumerate(d['ins']):
                k=d['ii']==jj
                a=(mu[m.rcol]-d['yr'])[k]
                B=np.linalg.cholesky(C[np.ix_(k,k)])
                y,u=np.linalg.solve(B,np.c_[a-a.mean(),np.ones(len(a))]).T
                p0=y-u*((u@y)/(u@u))
                target=np.array([p0@p0,np.log(u@u)+2*np.log(np.diag(B)).sum()])
                rr.append(np.max(abs(terms[jj]-target)))
            f=m.chi(x0,s,'A')[-1]
            rel.append(abs(f-score)/(1.+abs(f)))
            raw,b=regular.score(x0,'A',s)
            net.append(abs(score-(raw-.5*(terms.sum()-b[16]-b[19]))))
            errs.append(abs(f-score))
            if not meaning[1]:same.append(abs(regular.score(x0,'A',s)[0]-score))
        assert max(rr+v+net)<1.e-7 and max(same or [0])<1.e-6,(i,rr,v,net,same)
        assert max(errs)<3.e-5 and max(rel)<5.e-8,(i,errs,rel)
        out.append(dict(i=i,vel=meaning[0],noise=meaning[1],drop=meaning[2],era=meaning[3],
                       instruments=m.nj,RVs=m.nr,ncheck=len(errs),dense_max=max(errs),rel=max(rel),per_inst=max(rr),net=max(net),radial=max(v),old_max=max(same or [0]),jac=test))
        print(out[-1],flush=True)
    write('stellar_checks',out)
def testplan():
    r=[(i,p) for i in range(len(settings())) for p in ('none','c')]
    r+=[(i,p) for i in [1,2,5,7,8,9,12,14,15,24,25,26,28] for p in ('yr','lit')]
    return r
def output(i,key):return 'stellar%02d_'%i+key
def fit(idx):
    rep,ii=divmod(idx,len(testplan()))
    i,key=testplan()[ii]
    j=int(key!='none')
    sample.Model=Stellar;sample.Posterior=Anchors
    sample.run(K,j,453021+idx,[620,740,920,1100][rep],['rwalk','rslice','rwalk','rslice'][rep],
            [1.,.95,1.03,1.08][rep],key+'_none_main',None,output(i,key),.063,78+rep*6,data=choose(i))
def results():
    out=[]
    for i,key in testplan():
        j=int(key!='none');v,n,d,t=settings()[i]
        X,M,w,z,Z,E=load(K,j,[output(i,key)],2)
        r=dict(i=i,key=key,extraction=v,noise=n,drop=d,epoch=t,lnZ=z,nruns=len(Z),ess=ess(w),spread=np.ptp(Z),nominal=np.linalg.norm(E)/len(E))
        for l,val in enumerate(Z):r['z%d'%l]=val
        for k,y in dict(mb=M[:,5],awide=M[:,0],parallax=M[:,7],rr=X[:,9+7*j+3]).items():
            for tag,val in zip(('16','50','84'),quant(y,w,[.16,.5,.84])):r[k+tag]=val
        if j:
            more=orbit_values(X,M,'A',9,0)
            for k in ('p','m','K','e','alpha','i'):
                for tag,val in zip(('025','16','50','84','975'),quant(more[k],w)):r[k+tag]=val
        out.append(r)
    write('stellar_runs',out)
if __name__=='__main__':
    if sys.argv[1]=='test':probes()
    elif sys.argv[1]=='results':results()
    elif sys.argv[1]=='fit':fit(int(sys.argv[2]))
