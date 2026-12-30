"""Compare a planet on a resolved stellar pair with a satellite on B.

The wide pair is treated as rectilinear over this span. A1 and A2 use
a full inner Kepler fit, while B has its own sky position and proper
motion. The wide velocity is checked after the fit and is not a prior.
For a mirrored trial use exactly the same apparent displacement of B
relative to A's light centre. Normalize on the same surviving draws.
"""
from host_link import *

def weights(q):
    l=logsumexp(q)
    return np.exp(q-l)
def describe_pair(g,lab):
    a=g.a;d=g.A.d;A=g.A.r0
    t=next(x for x in rd(P/'targets.csv') if x['key']==g.key)
    z=rd(P/'data'/'gaia.csv')
    star,obj=[next(x for x in z if x['source_id']==t[k+'_id'])for k in ('a','b')]
    def coord(star):
        x,y=np.deg2rad([float(star[k])for k in ('ra','dec')])
        s,c=np.sin(x),np.cos(x);j,k=np.sin(y),np.cos(y)
        return np.array([[-s,c,0],[-j*c,-j*s,k],[k*c,k*s,j]])
    delta=coord(star)[:2]@coord(obj)[2]
    vr=np.full(g.N,float(star['radial_velocity']))if g.rv.n else g.rng.normal(0.,30.,g.N)
    mu=A[:,2:4]-vr[:,None]*a.plx/4.74047*delta
    B=g.xB
    vel=norm(B[:,2:4]-mu)*4.74047/a.plx
    M=d['mass']
    escape=np.sqrt(2.*T*T*(M+g.mb)/J/(float(t['sep'])*1000./a.plx))*4.74047
    F=d['frac']
    met=dict(vel=vel,ratio=vel/escape,esc=escape,plx=A[:,4],pB=B[:,5],muE=A[:,2],muN=A[:,3],
         shift=norm(A[:,2:4]-np.array([float(star[i])for i in ('pmra','pmdec')])),
         bmuE=B[:,2],bmuN=B[:,3],jB=g.jB,jA=d['j'],mass=M,F=F,m1=M*(1.-F),m2=M*F,period=d['h'][:,0],ecc=d['h'][:,1])
    tests=[('base',g.b0),('joined',g.b0+g.r0)]
    out=[]
    for typ,l in tests:
        for order in ('both','brighter'):
            mask=np.ones(g.N,bool)if order=='both'else F<=.5
            if not sum(mask):continue
            u=weights(l[mask]);w=np.zeros(g.N);w[mask]=u
            r=dict(**lab,mode=typ,ordering=order,used=sum(mask),ess=1./(u@u),peak=max(u),
                   ln=logsumexp(l[mask])-np.log(sum(mask)),below=w@(vel<escape),reversed=w@(F>.5),
                   stellar=w@(np.minimum(F,1.-F)*M>=80.),parity=w@(F>.45))
            for k,v in met.items():qstats(r,k,v,w)
            out.append(r)
    return out

def compact(h):
    d=h[:,3:].reshape(-1,2,2)
    return np.linalg.svd(d,compute_uv=False)[:,0]

class Joint:
    def __init__(self,source,code,form,rep,seed,N,spec,mb):
        self.N=N;self.rng=np.random.default_rng(seed)
        self.key=key='w'+code[1:3]
        self.A=A=Primary(source,code,form,rep,N,self.rng);self.a=a=A.a
        self.mb=mb
        self.m=np.full(N,mb)
        self.plx=p=np.full(N,a.plx)
        method=spec if spec in ('agis','all','strict','median')else 'standard'
        sigma={'loose':3.,'tight':.04}.get(spec,.2)
        self.B=B=Companion(a,key,method,sigma,spec=='scaled')
        self.b0,self.xB,self.jB=B.value(A.r0[:,4],rng=self.rng)
        self.rv=rv=Doppler(key)
        self.long=(-A.d['frac'][:,None]*velocity(A.d['h'],p,rv.t)if rv.n else np.zeros((N,1)))
        self.r0=rv.score(self.long)
        self.error=max(A.test,B.error,rv.error)
        self.checkshort=0.;self.equal=0.;self.validated=False
        self.constant=dict(nA=a.n,nB=B.n,paired=B.paired,nrv=rv.n,bflag=B.flags,
             plx=a.plx,plx_sys=sigma,mB=mb,method=method)
    def small(self,u,law):
        n=self.N
        p=.5*600.**u[:,1]
        mp=13.**u[:,0]if law=='high'else .001*100.**u[:,0]*self.m
        # B's total mass includes a possible satellite. Do not
        # increase that total when assigning a reflex displacement.
        rel=(self.m/J*(p/Y)**2)**(1./3.)
        e=u[:,2]*np.minimum(.70,1.-3.*RJ/rel)
        assert min(e)>=0.
        c=2.*u[:,3]-1.;w=T*u[:,4];node=T*u[:,5]
        a,b=np.cos(node),np.sin(node);g,d=np.cos(w),np.sin(w)
        alpha=self.plx*rel*(mp/self.m)
        h=np.c_[p/Y,e,u[:,6]-.5,alpha[:,None]*np.c_[a*g-b*c*d,b*g+a*c*d,-a*d-b*c*g,-b*d+a*c*g]]
        self.checkshort=max(self.checkshort,max(abs(compact(h)-alpha)))
        return dict(par=h,mp=mp,amp=alpha)
    def solve(self,u,law,primary,mirror):
        a=self.a;A=self.A;B=self.B;d=A.d
        b=self.small(u,law)
        obj=params(a,d,d['mass'],primary)
        if mirror:
            f=-1./obj['beta']
            aa=copy_orbit(obj,u,self.plx,b,f,self.m)
            shift=b['par'][:,3:]+obj['beta']*aa['par'][:,3:]
            self.equal=max(self.equal,np.max(abs(shift)))
            assert self.equal<1.e-8
        else:
            m=obj['host']
            # Log-uniform in 1..13 MJ, or in .001..0.1 of the
            # component mass with the stellar-planet cap also applied.
            mp=13.**u[:,7] if law=='high' else .001*m*(np.minimum(.10,13./m)/.001)**u[:,7]
            aa=orbit(obj,.5*600.**u[:,8],u[:,9:14],self.plx,mp)
        v=vector(obj,aa)
        if not self.validated:self.error=max(self.error,A.check(v));self.validated=True
        gain,xa=A.change(v)
        fast=B.project(b['par'])
        self.last_pa=xa[:,4];self.last_par=b['par']
        self.last_xa=xa;self.last_apar=aa['par']
        a0=B.value(xa[:,4]);b1=B.value(A.r0[:,4],fast)
        ab=B.value(xa[:,4],fast)
        r=self.r0
        if primary==1 and self.rv.n:
            self.last_curve=velocity(aa['par'],self.plx,self.rv.t)
            # A mirrored orbit beyond the common mass ceiling will
            # always be rejected below. Do not extrapolate its spectrum.
            self.last_curve[aa['mp']>13.]=0.
            r=self.rv.both(self.long,self.last_curve)
        vals=dict(null=self.b0,B=b1,A=a0+gain,both=ab+gain)
        hs=obj['host'];p=aa['par'][:,0]
        radius=(hs/J*p**2)**(1./3.)
        clearance=radius*(1.-aa['par'][:,1])
        var=dict(m=b['mp'],period=b['par'][:,0]*Y,amp=b['amp'],planet=aa['mp'],pA=p*Y,ampA=aa['amp'],
                f=d['frac'],RV=r-self.r0,common=gain,dp=xa[:,4]-A.r0[:,4])
        ok=(aa['guard']>=5.)&(aa['mp']<=13.)&(aa['mp']>0.)&(b['mp']<.5*self.m)
        if law=='high':ok&=aa['mp']>=1.
        # Conservative finite-radius screen for stellar planets.
        ok&=clearance>=np.maximum(3.*RJ,2.*.0046505*(hs/J)**.8)
        return var,vals,self.r0,r,ok,aa['guard']
def copy_orbit(o,u,plx,b,factor,mb):
    m=b['mp']*(o['host']/mb)**(2./3.)*abs(factor)
    return orbit(o,b['par'][:,0]*Y,u[:,2:7],plx,m,b['par'][:,1],scale=factor)
def merge(seq):
    return {k:np.concatenate([g[k]for g in seq])for k in seq[0]}
def evaluate(g,u,law,primary,mirror,rep,lab):
    blocks=[g.solve(z,law,primary,mirror) for z in u]
    q,t=[merge(x)for x in zip(*blocks)if isinstance(x[0],dict)]
    r0,r,ok,guard=[np.concatenate(x)for x in list(zip(*blocks))[2:]]
    label=dict(**lab,host=primary,law=law,matched=int(mirror),draws=len(ok),check=g.error,equal=g.equal,axis_err=g.checkshort)
    print(g.key,primary,law,mirror,'fraction',ok.mean(),'errors',g.error,g.equal,flush=True)
    out=[];cells=[];peaks=[]
    coverage=dict(**label,accepted=sum(ok),ordered=sum(ok&(q['f']<=.5)),guard8=sum(ok&(guard>=8.)))
    for dop in ([0,1]if g.rv.n and primary==1 else [int(g.rv.n>0)]):
        S={k:x+(r0 if k in ('null','B')else r) if dop else x for k,x in t.items()}
        # Preserve the dominating draws to identify nonconvergence
        # and possible scan aliases. These are not candidate estimates.
        if ok.any():
            ix=np.flatnonzero(ok)
            for name in ('A','B','both'):
                u=ix[np.argsort(S[name][ix])[-12:][::-1]]
                norm0=logsumexp(S[name][ix])
                for i in u:
                    peaks.append(dict(**label,doppler=dop,which=name,draw=i,
                        original=g.A.d['orig'][i%g.N],weight=np.exp(S[name][i]-norm0),
                        change=S[name][i]-S['null'][i],**{k:t[i] for k,t in q.items()}))
        for name,sel in [('base',ok),('ordered',ok&(q['f']<=.50)),('separated',ok&(guard>=8.)),('longer',ok&(q['pA']>=2.)&(q['period']>=2.))]:
            if sum(sel)<8:continue
            z=summary(S,{k:q[k]for k in ('m','period','amp','planet','pA','ampA')},sel,True)
            out.append(dict(**label,doppler=dop,screen=name,**z))
            if name!='base' or dop!=int(g.rv.n>0):continue
            for lo,hi in [(.5,3.),(3.,10.),(10.,30.),(30.,100.),(100.,301.)]:
                for mlo,mhi in ((0.,1.),(1.,5.),(5.,13.01)):
                    ss=sel&(q['period']>=lo)&(q['period']<hi)&(q['m']>=mlo)&(q['m']<mhi)
                    if sum(ss)<8:continue
                    cells.append(dict(**label,doppler=dop,lo=lo,hi=hi,mlo=mlo,mhi=mhi,**summary(S,{},ss)))
    return out,cells,coverage,peaks
def run():
    tag,source,codes,forms,power,repeat,specs,masses,laws,sites=sys.argv[1:11]
    jobs=list(product(codes.split(','),forms.split(','),specs.split(','),map(float,masses.split(','))))
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(jobs))
    code,form,model,mb=jobs[i]
    N=1<<int(power)
    seed=zlib.crc32(f'{tag}_{code}_{form}_{rep}_{power}_{repeat}'.encode())
    g=Joint(source,code,form,rep,seed,N,model,mb)
    lab=dict(key=g.key,tag=tag,source=source,code=code,form=form,spec=model,rep=rep,seed=seed,n=N,**g.constant)
    print(lab,flush=True)
    d=WIN/tag;d.mkdir(exist_ok=True)
    stem=f'{code}_{form}_{model}_{mb}_{rep}.csv'
    pairs=describe_pair(g,lab)
    power=int(power);repeat=int(repeat)
    u=qmc.Sobol(14,seed=seed).random_base2(power+repeat).reshape(-1,N,14)
    # Randomize pairing within each Sobol block. Reusing the same
    # posterior row at the same net index would correlate periods.
    for chunk in u:g.rng.shuffle(chunk)
    allruns=[];parts=[];covers=[];high=[]
    for law,primary,mir in product(laws.split(','),map(int,sites.split(',')),(False,True)):
        rows,bars,c,p=evaluate(g,u,law,primary,mir,rep,lab)
        allruns+=rows;parts+=bars;covers.append(c);high+=p
    save(d/('pair_'+stem),pairs)
    save(d/('support_'+stem),covers)
    if high:save(d/('top_'+stem),high)
    if allruns:save(d/('joint_'+stem),allruns)
    if parts:save(d/('cells_'+stem),parts)
if __name__=='__main__':run()
