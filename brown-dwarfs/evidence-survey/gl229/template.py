"""A spectral disentangling and held-out-epoch test, using only observed spectra.
Learn a single line pattern or a regularized shared + difference pair of patterns
on OTHER epochs. The template has no absolute velocity reference. The purpose of
the common component is to constrain changes in the mass-weighted velocity.
"""
from prepare import *
from scipy.sparse import csr_matrix,diags,vstack,hstack,eye
from scipy.sparse.linalg import spsolve
from scipy.optimize import minimize
published=read(D.parent/'inputs'/'gl229_double.csv')
pair=np.array([[float(r[k]) for k in ['Ba','Bb']] for r in published])*.001
pubt=np.array([float(r['mjd']) for r in published])
f=.473
mu=.33
def expected(rel):return mu+np.array([-f,1.-f])*rel[...,None]
nominal=expected(REL)
cat=nominal.copy()
for i in np.where(E<7)[0]:
    ep=E[i]
    cat[i]+=pair[ep]-expected(curve(pubt[ep]))
def samplemat(x,g):
    # Linear observation matrix on a regularly spaced latent-rest grid.
    N=len(g);u=(x-g[0])/(g[1]-g[0])
    k=np.floor(u).astype(int);assert np.min(k)>=0 and np.max(k)<N-1
    J=np.column_stack([k,k+1]).ravel()
    v=u-k
    return csr_matrix((np.column_stack([1.-v,v]).ravel(),J,np.arange(0,2*len(x)+1,2)),shape=(len(x),N))
def components(data,i,avoid=7):
    x,y,w,trans=data[i]
    a=np.flatnonzero((ROLE=='A')&(E==E[i])).item()
    ax,ay,aw,at=data[a]
    q=aw>0
    star=CubicSpline(ax[q],ay[q])(x)
    # Require live primary pixels. Protect against the ends of a gap.
    g=np.interp(x,ax,q.astype(float),left=0.,right=0.)>.85
    w=w*g
    star=np.clip(star,-.7,.7)
    return x,y,w,star
def make_template(data,train,velocity,ratio=.65,dt=1.2,split=False,reg=1.,stellar=True,lowpass=0.):
    # Amplitudes are measured for the high-passed data. Fix the template
    # normalization only inside its training sample.
    w1=1./(1.+ratio);w2=1.-w1
    grid=np.arange(np.min(data[:,0])-45.,np.max(data[:,0])+47.,dt)
    N=len(grid)
    rows=[];ys=[]
    for i in train:
        x,y,w,star=components(data,i)
        if stellar:q,b=project(y,w,star)
        else:q,b=project(y,w,star*0.)
        s=np.sqrt(w)
        a=samplemat(x-velocity[i,0],grid)*w1;b=samplemat(x-velocity[i,1],grid)*w2
        v=hstack([a+b,.5*(b-a)],format='csr') if split else a+b
        rows.append(v.multiply(s[:,None]))
        ys.append(s*q)
    M=vstack(rows,format='csr');z=np.concatenate(ys)
    curv=diags([1.,-2.,1.],[0,1,2],shape=(N-2,N),format='csr')
    P=reg*(55.*eye(N)+180.*(curv.T@curv))
    if split:
        from scipy.sparse import block_diag
        P=block_diag([P,P*2.+500.*eye(N)])
    K=M.T@M+P
    sol=spsolve(K.tocsc(),M.T@z)
    A=sol[:N];B=A
    if split:A=A-.5*sol[N:];B=B+.5*sol[N:]
    if lowpass:
        # A sub-resolution ripple in the learned templates adds large gradients
        # with little correlation to held-out data. Hold the filter fixed across
        # detectors, epochs and projected velocities within each sensitivity run.
        A=smooth(A,lowpass/dt);B=smooth(B,lowpass/dt)
    return CubicSpline(grid,A),CubicSpline(grid,B),np.std(A),np.std(B)
def epochs_to_train(ep,blocks=False,cutoff=7):
    train=np.where((ROLE=='B')&(E<cutoff))[0]
    remove=[ep]
    if blocks:
        for block in [[0,1],[3,4],[5,6],[7,8]]:
            if ep in block:remove=block
    return train[~np.isin(E[train],remove)]
class Profile:
    def __init__(self,data,ids,templates,ratio=.65,fixed=False,stellar=True):
        self.records=[];self.ratio=ratio;self.fixed=fixed;self.stellar=stellar
        for i in ids:
            x,y,w,star=components(data,i);g=w>0
            x=x[g];y=y[g];s=np.sqrt(w[g])
            assert len(x)>128
            X=np.array([np.ones(len(x)),(x-x.mean())*.001,star[g]] if stellar else [np.ones(len(x)),(x-x.mean())*.001])
            Q=np.linalg.qr((X*s).T,mode='reduced')[0].T
            F,G=templates[:2]
            ry=y*s-Q.T@(Q@(y*s))
            self.records.append((i,x,ry,s,Q,F,G))
        self.n=sum(len(z[1]) for z in self.records)
    def translate(self,d,speed):
        # Translate only the measured, fitted binary signal of each test exposure.
        # Refit each nod amplitude at the combined two-speed fit. Carry over
        # its observed residuals and reproject the translated line pattern onto
        # the original nuisance complement. This tests local response conditional
        # on the template. It cannot assess bias from template mismatch.
        beta=self.eval(d,return_scales=True)
        delta=d[0]+np.array([-f,1.-f])*d[1]
        for t,(i,x,ry,s,Q,F,G) in enumerate(self.records):
            va,vb=nominal[i]+delta
            def model(v):return beta[t]@np.stack([F(x-v-va),G(x-v-vb)])*s
            diff=model(speed)-model(0.)
            ry+=diff-Q.T@(Q@diff)
    def eval(self,d,detail=False,return_scales=False):
        # d = [center correction, relative-velocity correction]
        delta=d[0]+np.array([-f,1.-f])*d[1]
        c=0.;chi=0.;scales=[];singular=[]
        for i,x,ry,s,Q,F,G in self.records:
            a,b=nominal[i]+delta
            Z=np.stack([F(x-a),G(x-b)])*s
            Z-=((Z@Q.T)@Q)
            if self.fixed:
                L=Z[0]+self.ratio*Z[1]
                amp=ry@L/(L@L)
                beta=np.array([amp,amp*self.ratio])
            else:
                A=Z@Z.T
                u=Z@ry
                beta=np.linalg.solve(A+np.eye(2)*1.e-4,u)
            residual=ry-beta@Z
            v=residual@residual
            # Conditional relative error scale for each nod pair and detector.
            c+=.5*len(x)*np.log(v/len(x))
            chi+=v;scales.append(beta)
            if detail:singular.append(.5*len(x)*np.log((ry@ry)/v))
        if return_scales:return scales
        if detail:return dict(chi=chi,n=self.n,cost=c,ba=np.median(scales,axis=0)[0],
                              bb=np.median(scales,axis=0)[1],power=np.sum(singular))
        return c
    def curve(self,x,delta=0.):
        return np.array([self.eval((dx,delta)) for dx in x])
def estimate(fun,initial=None):
    if initial is None:initial=[0.,0.]
    fit=minimize(fun,initial,method='L-BFGS-B',bounds=((-4.,4.),(-5.,5.)),options={'eps':2.e-5,'ftol':1.e-12,'maxiter':100})
    p=fit.x
    h=.04
    u=np.eye(2)*h
    z=fun(p)
    H=np.zeros((2,2))
    for i in range(2):H[i,i]=(fun(p+u[i])+fun(p-u[i])-2*z)/h**2
    H[0,1]=H[1,0]=(fun(p+u.sum(0))+fun(p-u.sum(0))-fun(p+u[0]-u[1])-fun(p-u[0]+u[1]))/(4*h*h)
    cov=np.linalg.pinv(H)
    one=minimize_scalar(lambda x:fun((x,0.)),bounds=(-3.,3.),method='bounded')
    sig=np.sqrt(np.maximum(np.diag(cov),0.))
    v=one.x
    va,vb=p[0]+np.array([-f,1.-f])*p[1]
    s=np.sqrt((h*h)/max(1.e-6,fun((v+h,0.))+fun((v-h,0.))-2.*one.fun))
    return dict(shift=p[0],relative=p[1],err=sig[0],err_rel=sig[1],cov=cov[0,1],free_cost=z,forced=v,
                forced_err=s,forced_cost=one.fun,null_cost=fun((0.,0.)),da=va,db=vb,ok=int(fit.success))
designs=[
 dict(name='reference'),dict(name='alternate_band',tag=1),dict(name='blocks',blocks=True),
 dict(name='published',source='published'),dict(name='two',split=True),dict(name='fixed',fixed=True),
 dict(name='brighter',ratio=.9),dict(name='fainter',ratio=.42),dict(name='low_penalty',reg=.28),
 dict(name='strict',threshold=.93),dict(name='common',variant='common'),dict(name='standard',variant='standard'),
 dict(name='red_two',tag=1,split=True),dict(name='red_standard',tag=1,variant='standard'),
 dict(name='red_common',tag=1,variant='common'),dict(name='red_strict',tag=1,threshold=.93),
 dict(name='local',variant='local'),dict(name='red_local',tag=1,variant='local'),
 dict(name='inject_p',inject=.40),dict(name='inject_m',inject=-.40),
 dict(name='red_p',tag=1,inject=.40),dict(name='red_m',tag=1,inject=-.40),
 dict(name='red_blocks',tag=1,blocks=True),dict(name='red_published',tag=1,source='published')]
designs.extend(dict(name='omit%d_%d'%(b,j),tag=b,omit=j) for b in (0,1) for j in range(6))
for lp in (.75,1.25,1.80,2.40):
    for band in (0,1):
        for inj in (0.,.40,-.40):
            designs.append(dict(name='lowpass_%.2f_%s_%+.1f'%(lp,band,inj),tag=band,lowpass=lp,
                            **(dict(inject=inj) if inj else {})))
def run(task):
    spec=designs[task];name=spec['name'];tag=spec.get('tag',0);var=spec.get('variant','mixed')
    proc=processed(tag,var,spec.get('threshold',.78))
    source=spec.get('source','inner');velocity=nominal if source=='inner' else cat
    ratio=spec.get('ratio',.65)
    ans=[];individual=[];power=[]
    for ep in range(9):
        train=epochs_to_train(ep,spec.get('blocks',False))
        test=np.where((E==ep)&(ROLE=='B'))[0]
        assert not (set(test)&set(train)) and max(E[train])<7
        base=dict(name=name,epoch=ep,train=len(train),test=len(test),band=tag,mjd=T[test].mean(),nom_rel=REL[test].mean(),vel=source,calib=var)
        fits=[]
        for j,seg in enumerate(proc):
            if j==spec.get('omit',-1):continue
            tm=make_template(seg,train,velocity,ratio,split=spec.get('split',False),reg=spec.get('reg',1.),lowpass=spec.get('lowpass',0.))
            fit=Profile(seg,test,tm,ratio,fixed=spec.get('fixed',False))
            fit.label=j+3+6*tag
            fits.append(fit)
        def gather(d):return sum(v.eval(d) for v in fits)
        row=estimate(gather)
        if 'inject' in spec:
            pre=np.array([row['shift'],row['relative']])
            for fit in fits:fit.translate(pre,spec['inject'])
            row=estimate(gather,pre+[spec['inject'],0.])
            base.update(unshifted=pre[0],before_rel=pre[1],injected=spec['inject'],
                        recovered=row['shift']-pre[0],cross=row['relative']-pre[1])
        for fit in fits:
            if 'omit' not in spec and not spec.get('lowpass',0.):
                par=estimate(fit.eval)
                individual.append(dict(base,segment=fit.label,**par,**fit.eval([par['shift'],par['relative']],True)))
            r=fit.eval([row['shift'],row['relative']],True)
            power.append(dict(base,segment=fit.label,**r))
        ab=expected(REL[test].mean())
        row.update(common=mu+row['shift'],ba=ab[0]+row['da'],bb=ab[1]+row['db'],drel=REL[test].mean()+row['relative'])
        ans.append(dict(base,**row))
        print(name,ep,'common',round(row['common'],3),round(row['err'],3),'relative',round(row['drel'],3),round(row['err_rel'],3),flush=True)
    write('joint_%02d'%task,ans)
    if individual:write('segments_%02d'%task,individual)
    write('profile_%02d'%task,power)
if __name__=='__main__':run(int(sys.argv[1]))

