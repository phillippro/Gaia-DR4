"""Importance sampling of the J1351 A host-planet and B satellite models.

The target measure is that of host_signal.py. The frequency map and its
phase, eccentricity and mass proposals are used ONLY for numerical
integration. A defensive fraction follows the original law, and every
point is divided by the full mixture density. Period-proposal weights
include the log-frequency Jacobian. All modes retain both RV signs.
"""
from host_signal import *
from host_integral import Published,Raw,load_sky
import host_rvs_search as search
import time
L=np.log(600.)
P1=1.2607845077307545
P2=1.7798614280380036
FOCUS={'one':P1,'two':P2,'three':2.657368972429797}
class Map:
    def __init__(self,vis,kind,p0=.4,res=12.):
        self.p0=p0
        ref,part,wt,jit=case(kind)
        R,t,y,s,_,aux,_=search.read_visits(ref,part,wt,vis)
        keep,X=search.nuisance(R,t,'drift')
        assert np.all(keep)
        self.baseline=np.ptp(t)
        j,w,beta,C,g,jest=search.projection(y,X,s,aux is not None)
        n=int(np.ceil(res*self.baseline*(2.-1./300.)))
        self.bound=b=np.linspace(1./300.,2.,n+1)
        f=np.sqrt(b[1:]*b[:-1])
        self.log0=np.log(b[1:]/b[:-1])/L
        angle=T*f[:,None]*t
        Z=np.stack([np.cos(angle),np.sin(angle)],2)
        A=(Z.transpose(0,2,1)*w)@X
        H=(Z.transpose(0,2,1)*w)@Z-A@C@A.transpose(0,2,1)
        l,U=np.linalg.eigh(H)
        assert min(l[:,0])>0.
        cap=search.amplitude(1./f)
        exact,co=search.clipped(l,U,np.einsum('fij,i->fj',Z,g),cap)
        self.phase=np.arctan2(-co[:,1],co[:,0])/T
        self.mass=13.*np.linalg.norm(co,axis=1)/cap
        self.scale=np.clip(.165/np.sqrt(exact+1.),.032,.15)
        # A tempered circular period map across the full frequency
        # range plus a small, explicit stratum for the two RV peaks.
        z=self.log0*np.exp(.415*exact)/(1.+.16*exact)
        q=sum(np.exp(-.5*((f-1./p)*self.baseline/.118)**2)for p in [P1,P2])
        self.prob=.78*z/z.sum()+.22*q/q.sum()
        self.cdf=np.r_[0.,np.cumsum(self.prob)]
        self.cdf[-1]=1.
        self.peak=1./f[exact.argmax()]
        self.max=float(max(exact))
        assert abs(self.prob.sum()-1.)<1.e-12 and abs(self.log0.sum()-1.)<1.e-10
    def sample(self,h,x,law,mirror):
        # x has 14 physical uniforms followed by a mixture indicator.
        # Each Sobol point is paired randomly to an A orbit in this block.
        o=params(h.a,h.A.d,h.A.d['mass'],1)
        mass=o['host'];N=len(x);side=0 if mirror else 7
        u=x[:,:14].copy()
        v=u[:,side:side+7]
        g=x[:,14]>=self.p0
        j=np.searchsorted(self.cdf,v[:,1],side='right')-1
        frac=(v[:,1]-self.cdf[j])/self.prob[j]
        b=self.bound
        f=b[j]*np.exp(L*self.log0[j]*frac)
        v[g,1]=np.log(2./f[g])/L
        f=2.*np.exp(-L*v[:,1])
        i=np.clip(np.searchsorted(b,f,side='right')-1,0,len(b)-2)
        assert np.all(i[g]==j[g])
        # The projected RV curve is cos(M+omega) for a circular
        # trajectory, up to an undetermined sign. Use a wrapped
        # Cauchy law modulo half a cycle and randomize the sign.
        phi=self.phase[i];s=self.scale[i]
        ph=2.*v[:,6]
        off=s*np.tan(np.pi*(np.mod(ph,1.)-.5))
        v[g,6]=np.mod((phi-v[:,4]+.5+off+.5*np.floor(ph))[g],1.)
        eta=v[:,6]-.5+v[:,4]
        r=np.exp(-2.*T*s)
        qphi=(1.-r*r)/(1.+r*r-2.*r*np.cos(2.*T*(eta-phi)))
        # Low eccentricity is favored in the proposal, with full prior
        # support on the original physical screen in every experiment.
        v[g,2]=1.-np.sqrt(1.-v[g,2])
        qe=2.*(1.-v[:,2])
        sini=np.sqrt(1.-(2.*v[:,3]-1.)**2)
        trial=self.mass[i]*(mass/620.)**(2./3.)/np.maximum(.04,sini)
        support=h.m if mirror else mass
        if mirror:trial*=o['beta']*(h.m/mass)**(2./3.)
        if law=='high':
            start=np.ones(N);slope=np.full(N,np.log(13.))
        else:
            start=.001*support
            slope=np.log(np.minimum(.1,13./support)/.001)
        center=np.clip(np.log(np.maximum(trial,.00001)/start)/slope,0.,1.)
        scale=.56/slope
        lower=np.arctan(-center/scale)
        width=np.arctan((1.-center)/scale)-lower
        v[g,0]=(center+scale*np.tan(lower+v[:,0]*width))[g]
        qm=1./(scale*width*(1.+((v[:,0]-center)/scale)**2))
        q=self.prob[i]/self.log0[i]*qe*qm*qphi
        total=self.p0+(1.-self.p0)*q
        assert np.all((u>=0.)&(u<=1.)) and np.min(total)>=self.p0
        return u,-np.log(total),g
def case(name):
    return {'pub':('pipeline','all','main',0.),'gl':('gl752','all','main',0.),
        'j1':('gl752','all','main',1.),'j2':('gl752','all','main',2.),
        'w21':('w21','all','main',0.),'metal':('gl752','metal','main',0.),
        'core':('gl752','core','main',0.),'safe':('gl752','all','safe',0.)}[name]
def rv_model(vis,name):
    ref,part,w,j=case(name)
    return Published(vis)if name=='pub'else Raw(ref,part,w,vis,j)
def prepare(tag,code,form,src,rep,level,repeat,kind,vis,law,match,spill=.4):
    seed=zlib.crc32(f'{tag}_{code}_{form}_{rep}_{level}_{repeat}_{kind}_{vis}_{law}_{int(match)}'.encode())
    n=1<<level
    h=Joint(src,code,form,rep,seed,n,'standard',50.)
    orig=h.r0
    h.rv=rv_model(vis,kind)
    h.long=-h.A.d['frac'][:,None]*velocity(h.A.d['h'],h.plx,h.rv.t)
    h.r0=h.rv.score(h.long)
    verify=0.
    if vis=='all'and kind=='pub':
        # Verify against the original 24-point integration on these
        # same samples, independently reading the exposure metadata.
        rv=Doppler('w23',nj=24)
        z=rv.score(h.long)
        verify=max(abs(orig-z))
        assert verify<1.e-5,verify
    h.rv.test(h.long[:4])
    lab=dict(tag=tag,key=h.key,code=code,form=form,src=src,kind=kind,vis=vis,nrv=h.rv.n,law=law,matched=int(match),rep=rep,
           N=n,repeat=1<<repeat,base_seed=seed,verify=verify,prior=spill)
    return h,lab
def simulate(h,lab,law,match,kind,vis,power,repeat,seed,spill):
    model=Map(vis,kind,spill)
    n=1<<power
    u=qmc.Sobol(15,seed=seed).random_base2(power+repeat).reshape(-1,n,15)
    z=defaultdict(list);s=defaultdict(list)
    for j,x in enumerate(u):
        h.rng.shuffle(x)
        a,adj,t=model.sample(h,x,law,match)
        par,val,l0,l,ok,guard=h.solve(a,law,1,match)
        q=0 if match else 7
        if j==0 or j==(1<<repeat)-1:
            ix=np.flatnonzero(ok)
            v=h.last_curve
            for i in (ix[:2],ix[np.argsort((l+adj)[ix])[-3:]]):
                h.rv.test(h.long[i]+v[i]);h.rv.test(h.long[i]-v[i])
        m=a[:,q+4]+a[:,q+6]-.5
        meta=dict(**par,e0=a[:,q+2],unitmass=a[:,q],unitP=a[:,q+1],inc=a[:,q+3],xphi=np.cos(2.*T*m),
                  guard=guard,pass5=ok,correct=adj,proposal=t,rb=l0,ra=l,sky=val['A']-val['null'])
        for k,b in meta.items():z[k].append(b)
        for k,b in val.items():s[k].append(b)
        if j==0:print(lab,'support',ok.mean(),model.peak,model.max,h.rv.diag(),flush=True)
    a=records(z);b=records(s)
    w=np.exp(a['correct'])
    out=dict(**lab,samples=len(w),accepted=sum(a['pass5']),valid=(w@a['pass5'])/len(w),norm=w.mean(),maxweight=max(w),
             power=model.max,peak=model.peak,grid=len(model.log0),equal=h.equal,axis=h.checkshort,verify_sky=h.error,**h.rv.diag())
    for k in ('unitmass','unitP','inc','xphi','e0'):
        out[k]=w@a[k]/w.sum()
    return a,b,out
def reduce(tag,lab,a,b,meta):
    adj=a['correct']
    tables=[];pieces=[];peaks=[]
    q={k:a[k]for k in ('pA','planet','ampA','period','m','amp')}
    for method in ('sky','joint','rv'):
        SS={}
        for k,v in b.items():
            r=a['rb']if k in ('null','B')else a['ra']
            if method=='rv':v=b['null']
            SS[k]=v+adj+(r if method!='sky'else 0.)
        ok=a['pass5']
        ix=np.flatnonzero(ok)
        vals={k:logsumexp(v[ok])for k,v in SS.items()}
        measure=np.exp(adj[ok]).sum()
        d=dict(**lab,method=method,used=len(ix),base_mass=measure)
        r=summary(SS,q,ok,True)
        r.update({k:v-np.log(measure)for k,v in vals.items()})
        # Half differences use a ratio to the common null in each
        # half. This cancels the differences in accepted prior volume.
        tables.append({**d,**r})
        ixall=ix
        for s in ('A','both'):
            if method!='joint':continue
            ind=ixall[np.argsort(SS[s][ixall])[-16:][::-1]]
            for j,i in enumerate(ind):
                peaks.append(dict(**lab,which=s,rank=j+1,index=i,weight=np.exp(SS[s][i]-vals[s]),
                  **{k:a[k][i]for k in ('pA','planet','ampA','period','m','amp','sky','RV','correct','guard','proposal')}))
        ca=a['pA']
        splits=[('any',ok),('first',ok&(ca<3.)),('short',ok&(ca>=3.)&(ca<10.)),('mid',ok&(ca>=10.)&(ca<40.)),
                ('late',ok&(ca>=40.)&(ca<100.)),('long',ok&(ca>=100.))]
        for key,p in FOCUS.items():
            v=abs(1./ca-1./p)*1900.
            for width in (.25,1.,3.):
                splits.append((key+'_'+str(width),ok&(v<width)))
        for name,m in splits:
            if sum(m)<10:continue
            d0=dict(**d,region=name,count=sum(m),prior_mass=np.exp(adj[m]).sum()/measure)
            for k,v in SS.items():
                x=v[m]
                log=logsumexp(x)
                w=np.exp(x-log)
                d0[k]=log-vals[k]
                d0[k+'_ess']=1./(w@w)
                d0[k+'_peak']=max(w)
            pieces.append(d0)
    root=WIN/tag;root.mkdir(exist_ok=True)
    key='_'.join(str(lab[k])for k in ('code','form','kind','vis','law','matched','rep'))
    for name,t in [('result',tables),('support',[meta]),('regions',pieces),('largest',peaks)]:
        save(root/(name+'_'+key+'.csv'),t)
    r=next(d for d in tables if d['method']=='joint')
    print('joint',key,*[round(u,6)for u in [r['A']-r['null'],r['A_ess'],r['A_peak'],r['both']-r['A'],meta['norm'],meta['valid'],meta['quad']]],flush=True)
def main():
    tag,src,code,form,kinds,visits,laws,matches,power,repeat,prior=sys.argv[1:12]
    power=int(power);repeat=int(repeat);spill=float(prior)
    grid=list(product(kinds.split(','),visits.split(','),laws.split(','),map(int,matches.split(','))))
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(grid))
    kind,vis,law,match=grid[j]
    h,lab=prepare(tag,code,form,src,rep,power,repeat,kind,vis,law,match,spill)
    a,b,m=simulate(h,lab,law,match,kind,vis,power,repeat,lab['base_seed'],spill)
    reduce(tag,lab,a,b,m)
if __name__=='__main__':main()
