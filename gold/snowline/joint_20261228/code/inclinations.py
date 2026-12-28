"""Inclination quadrature with local RV uncertainty, conditional on one period mode per planet."""
from observations import *
from scipy.special import logsumexp,ndtri
from scipy.stats import qmc
import argparse,time
NDRAW=512

def phase_draws(row,fit,N):
    """RV mode approximation. Use signed small e and transform the angle consistently."""
    star=row['star'];idx=int(row['slot']);sl=slice(idx*5,idx*5+5)
    mean=fit[star+'_x'][sl];cov=fit[star+'_cov'][sl,sl]
    seed=int(star)*2117+idx+328
    u=qmc.Sobol(5,scramble=True,seed=seed).random_base2(int(np.log2(N))+3)
    eig,U=np.linalg.eigh(cov)
    z=mean+(ndtri(np.clip(u,1.e-9,1-1.e-9))*np.sqrt(np.maximum(eig,0)))@U.T
    keep=(abs(z[:,2])<.98)&(abs(z[:,0]-mean[0])<.35)&(abs(z[:,1]-mean[1])<1.)
    z=z[keep][:N]
    if len(z)<N:
        z=np.concatenate([z,np.tile(mean,(N-len(z),1))])
    p,k,e,w,l=z.T
    p=np.exp(p);k=np.exp(k)
    w=w+np.pi*(e<0.)
    return p,k,abs(e),w,(l-w-C*float(row['t0'])/p)%C

def ast_basis(sky,row,siblings,rv,add_curvature=False):
    p,k,e,w,phase=rv
    # Profile over other known orbits. Do not turn an unmodelled long RV companion into a face-on planet.
    n=[]
    for other in siblings:
        if other['planet']==row['planet']:continue
        P=float(other['p'])
        size=sky.plx*float(other['K'])*P*86400*np.sqrt(1.-float(other['e'])**2)/(C*AU)
        if P>=65 and size>.006:
            n.append(sky.vectors(P,*[float(other[j]) for j in ['e','w','phase']])[:,:,0])
    if add_curvature:
        dt=sky.day/YEAR
        n.append(sky.response(np.c_[sky.c*dt**2,sky.s*dt**2]))
    y=sky.data
    B=sky.vectors(p,e,w,phase)
    rank=0
    if n:
        Q=basis(np.column_stack(n));rank=Q.shape[1]
        y=project(Q,y)
        B=project(Q,B.reshape(len(y),-1)).reshape(B.shape)
    # Optionally reconstructed Hipparcos position has its own two whitened components.
    dof=len(y)-sky.Q.shape[1]-rank
    if dof<4:return None
    mty=np.einsum('itm,i->tm',B,y)
    mtm=np.einsum('itm,ium->tum',B,B)
    scale=sky.plx*k*p*86400*np.sqrt(1.-e**2)/(C*AU)
    return mty,mtm,scale,y@y,dof,rank

def grid(rv,sky,row,siblings,gen,ncos=96,nnode=48,nu=24.,curvature=False):
    z=ast_basis(sky,row,siblings,rv,curvature)
    if z is None:return None,{}
    u,G,scale,yy,dof,rank=z
    # Nodes are uniform. tanh(s) extends both nearly face-on tails. The Jacobian restores isotropy.
    sx=(np.arange(ncos)+.5)*10./ncos-5.
    ci=np.tanh(sx)[None,:]
    prior=np.log(1.-ci**2)
    prior-=logsumexp(prior)
    # Xc + cos(i) Ys, Xs - cos(i) Yc
    a=scale[:,None]/np.sqrt(1-ci**2)
    b=ci*a
    h=a*u[0,:,None]+b*u[2,:,None]
    k=a*u[1,:,None]+b*u[3,:,None]
    A=a*a*G[0,0,:,None]+2*a*b*G[0,2,:,None]+b*b*G[2,2,:,None]
    B=a*a*G[1,1,:,None]+2*a*b*G[1,3,:,None]+b*b*G[3,3,:,None]
    D=a*a*G[0,1,:,None]+a*b*(G[0,3,:,None]+G[2,1,:,None])+b*b*G[2,3,:,None]
    nodes=C*(np.arange(nnode)+.5)/nnode
    cos=np.cos(nodes);sin=np.sin(nodes)
    phi=np.stack([-2*cos,-2*sin,cos**2,sin**2,2*cos*sin])
    # Integrate out a common multiplicative scale with an inverse-chi-squared prior.
    cube=np.stack([h,k,A,B,D],axis=2)@phi
    best=cube.min()
    cube=np.maximum(cube/float(nu+yy),-.999999999)
    lk=-.5*(nu+dof)*np.log1p(cube)
    logw=lk+prior[:,:,None]-np.log(len(rv[0])*nnode)
    logZ=logsumexp(logw)
    probs=np.exp(logw-logZ)
    I=probs.sum(axis=(1,2))
    node=probs.sum(axis=(0,1))
    cosi=probs.sum(axis=(0,2))
    summaries=dict(log_relative=float(logZ),null_red=yy/dof,best_red=max(0,yy+best)/max(1,dof-2),nprof=rank,dof=dof,
         rv_ess=1/(I@I),cos_ess=1/(cosi@cosi),node_ess=1/(node@node),ndraw=len(I),ncos=ncos,nnode=nnode,
         tail=cosi[abs(ci[0])>.995].sum(),delta=float(-best))
    # Systematic resampling from the discrete posterior, with no artificial jitter in the reported angles.
    point=(np.arange(NDRAW)+gen.random())/NDRAW
    select=np.minimum(np.searchsorted(probs.ravel().cumsum(),point),probs.size-1)
    gen.shuffle(select)
    ii,ic,jn=np.unravel_index(select,probs.shape)
    p,k,e,w,ph=rv
    return (p[ii],k[ii],e[ii],w[ii],ph[ii],ci.ravel()[ic],nodes[jn]),summaries

def draw_kinematics(a,gen):
    """Fallback proxy for poorly constrained RV modes. No inclination information is asserted."""
    p,k,e=[float(a[s]) for s in ('seed_p','seed_K','seed_e')]
    dt=np.clip(number(a['dp'],.1*p)/p,.025,.30)
    dk=np.clip(number(a['dK'],.2*k)/k,.08,.4)
    de=np.clip(number(a['de'],.1),.04,.22)
    # Minimum-mass uncertainty floor covers use of an amplitude from a nearby period solution.
    P=p*np.exp(gen.normal(0,dt,NDRAW))
    K=k*np.exp(gen.normal(0,dk,NDRAW))
    E=np.minimum(.969,abs(e+de*gen.normal(size=NDRAW)))
    return P,K,E,np.full(NDRAW,float(a['seed_w'])),np.full(NDRAW,float(a['seed_M']))

def isotropic(rv,gen):
    v=(np.arange(NDRAW)+.5)/NDRAW
    gen.shuffle(v)
    idx=gen.integers(0,len(rv[0]),NDRAW)
    return tuple(t[idx] for t in rv)+(2*v-1,C*gen.random(NDRAW))

def derive(sample,ms):
    p,k,e,w,ph,ci,node=sample
    q=fromK(p,ms,k,e,ci)
    mini=fromK(p,ms,k,e,0.)
    return np.stack([p,q,axis(p,ms,q),ms,e,mini,ci,node,k,w,ph])

def stats(arr):
    p,q,a,m,e,mini,ci,node,k,w,phase=arr
    v=lambda x:np.quantile(x,[.16,.5,.84])
    return dict(zip(('q16','q50','q84','a16','a50','a84','i16','i50','i84','msini16','msini50','msini84'),
                np.concatenate([v(q),v(a),v(np.rad2deg(np.arccos(ci))),v(mini)])),
        jupiter=np.mean((q>=.5)&(q<2.)),heavy=np.mean((q>=5)&(q<20)),over20=np.mean(q>=20),
        mass_gt_80=np.mean(q>=80),in_band=np.mean(abs(np.log10(a/(2.7*m)))<.075))

def run(outdir=R,fine=False,only=None):
    st=Store()
    fit=load(R/'rv_modes.npz')
    anchors=by(read(D/'anchors.csv'),'planet');modes=read(R/'rv_modes.csv');family=groups(modes,'star')
    samples=defaultdict(list)
    meta=[]
    target=[]
    g=0
    t=time.monotonic()
    for j,row in enumerate(modes):
        if row['role']=='nuisance' or (only and row['host'] not in only):continue
        key=row['planet'];star=int(row['star']);r=st.cal[star]
        info=anchors[key]
        rvok=bool(int(row['usable']))
        sky=st.gaia(star)
        m=float(r['msun'])
        sr=rng('star-mass',row['star'])
        ms=m*np.maximum(.65,1+.05*sr.normal(size=NDRAW))
        gen=rng('inclination',key)
        base=dict(key=len(target),planet=key,star=star,host=row['host'],role=row['role'],survey=r['primary'],snapshot=info['snapshot'],
                  original_mean_au=info['seed_a'],plotted_mj=info['fig_mj'],kind=info['fig_type'],flag=row['flag'],rv_ok=int(rvok),
                  arc=row['span'],visits=r['visits'],hip=int(sky is not None and sky.h),system_multiplicity=len(family[str(star)]))
        fallback=draw_kinematics(info,gen)
        rv=phase_draws(row,fit,128 if fine else 64)
        raw=isotropic(rv if rvok else fallback,gen)
        iso=derive(raw,ms)
        samples['isotropic'].append(iso)
        samples['reference'].append(derive(isotropic(fallback,gen),ms))
        post=iso
        backup=iso
        weak=iso
        quality=['rv'] if not rvok else []
        diag={}
        if sky is not None and rvok:
            kin,diag=grid(rv,sky,row,family[str(star)],gen,ncos=160 if fine else 96,nnode=80 if fine else 48)
            if kin is not None:
                if min(diag['node_ess'],diag['cos_ess'])<3.:
                    # Check concentrated modes with a finer angular integration.
                    kin,diag=grid(rv,sky,row,family[str(star)],gen,ncos=320 if fine else 224,nnode=192 if fine else 128)
                post=derive(kin,ms)
                g+=1
                for test,label in [(diag['rv_ess']<max(4,.04*len(rv[0])),'orbit_support'),
                  (diag['best_red']>3,'residual'),(diag['log_relative']<-5,'conflict'),
                  (number(r.get('plx_gap'),0.)>.05,'parallax'),(number(r['ipd'],0.)>5,'ipd'),
                  (diag['tail']>.30,'face_on'),(np.median(post[1])>80,'luminous')]:
                    if test:quality.append(label)
                for label,variant in [('gaia',st.gaia(star,with_hip=False)),('soft',st.gaia(star,floor=.10,extra=.05))]:
                    result,s=grid(rv,variant,row,family[str(star)],gen,ncos=112,nnode=64,curvature=(label=='soft'))
                    if result is None:continue
                    ex=derive(result,ms)
                    if label=='gaia':backup=ex
                    else:weak=ex
                    base[label+'_q50']=np.median(ex[1])
                    base[label+'_log_relative']=s['log_relative']
            else:quality.append('rank')
        elif sky is None:quality.append('no_astrometry')
        samples['unfiltered'].append(post)
        samples['gaia_only'].append(backup if not quality else iso)
        samples['soft'].append(weak if not quality else iso)
        final=post if not quality else iso
        samples['adopted'].append(final)
        tag='|'.join(quality) or 'pass'
        rec=dict(**base,ast_flag=tag,method='catalogue_proxy' if not rvok else 'rv_isotropic' if quality else 'inclination_fit',
                 raw_q50=np.median(post[1]),iso_q50=np.median(iso[1]),**diag,**stats(final))
        meta.append(rec)
        target.append(key)
        if only or len(meta)%10==0:
            print(len(meta),key,tag,'joint',round(rec['raw_q50'],2),'adopted',round(rec['q50'],2),round(time.monotonic()-t,1),'s',flush=True)
    outdir.mkdir(parents=True,exist_ok=True)
    save(outdir/'masses.csv',meta)
    fields='p q a m e msini ci node K w phase'.split()
    np.savez_compressed(outdir/'mass_samples.npz',**{k:np.asarray(v,dtype='f4') for k,v in samples.items()},
                        planet=np.array(target),fields=np.array(fields))
    from collections import Counter
    print(len(meta),'candidates',g,'inclination evaluations',Counter(u['method'] for u in meta if u['role']=='plot'),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--outdir',type=Path,default=R)
    p.add_argument('--fine',action='store_true')
    p.add_argument('--only',nargs='+')
    run(**vars(p.parse_args()))
