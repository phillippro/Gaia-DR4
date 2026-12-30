"""Apply resolved B spectra to the velocity-alias integration on A.

At an inserted stellar orbit the old chain's velocity jitter is no
longer a posterior draw. Recover the full conditional distribution over
the Gaia jitter and the shared red fraction on the quadrature grid.
Integrate the Gaia systemic velocity conditional on the very same A
orbit and noise, then evaluate the new B data. Use the same calculation
in the base, the band fits and their common complement.
"""
from rv_cubature import *
import stellar_bands as sb
import field_companion as fc
from field_companion_view import selected
from moon_cells import reduced
from rv_quadrature import grid
from ratio import insert
import hashlib
def red_jitter(noise,Y,lab,uniform):
    """Joint grid on red fraction and Gaia jitter. Flat offset per instrument."""
    total=np.zeros((len(Y),noise.nr))
    g=None
    for name,(ix,ops) in zip(noise.d['ins'],noise.models):
        y=Y[:,ix].copy(order='C');y-=y.mean(1,keepdims=True)
        q=ops.get(lab,ops['nominal'])
        if name=='Gaia':
            assert g is None
            p=(y@q.X).reshape(len(y),q.nr,q.n-1)
            g=((p*p).transpose(1,0,2)@q.slope).transpose(1,0,2)+q.intercept[None]
            js=noise.j*noise.d['jprior'][list(noise.d['ins']).index('Gaia')]
        else:total+=q.value(y)
    assert g is not None
    z=g+total[:,:,None]+noise.lw[None,:,None]
    L=logsumexp(z,axis=(1,2))
    pdf=np.exp(z-L[:,None,None])
    assert np.max(abs(pdf.sum((1,2))-1.))<1.e-9
    cdf=np.cumsum(pdf.reshape(len(Y),-1),axis=1)
    cdf[:,-1]=1.
    k,m=np.divmod((uniform[:,None]>cdf).sum(1),noise.nj)
    return L,noise.red[k],js[m]
def dense_anchor(m,y,r,jit):
    i=list(m.d['ins']).index('Gaia')
    k=m.d['ii']==i;t=m.d['tr'][k];e=m.d['er'][k]
    H=jit**2*r*np.exp(-abs(t[:,None]-t[None,:])/10.)
    H.flat[::len(t)+1]+=e**2+jit**2*(1.-r)
    v=np.linalg.solve(H,np.ones(len(t)))
    return np.r_[v@y[k]/v.sum(),1./v.sum()]
def state(m,X,j,noise,lab,uniform):
    h=HOSTS[j];n=m.nw+7*len(h)
    k=list(m.d['ins']).index('Gaia')
    obs=m.d['tr']
    old=X.copy()
    now=[];nom=[];e1=e2=e3=0.
    for a in range(0,len(X),384):
        s=slice(a,a+384)
        A=fc.predict(m,X[s],h,obs)[1][:,:,2];y=m.d['yr'][None,:]-A
        q,r,g=red_jitter(noise,y,lab,uniform[s])
        old[s,n+3]=r;old[s,n+6+k]=g
        if a==0:
            b=fc.gaia_anchor(m,old[s],h,A)
            for p in range(min(len(q),8)):
                u=dense_anchor(m,y[p],r[p],g[p])
                e1=max(e1,abs(u[0]-b[0][p]))
                e2=max(e2,abs(u[1]-b[1][p]))
            r0=residual(m,X[s][:8],j)
            np.testing.assert_allclose(noise.calc(y[:8]),noise.calc(r0),atol=1.e-6,rtol=1.e-10)
            np.testing.assert_allclose(noise.dense(y[0]),noise.calc(y[:1])[0],atol=2.e-6,rtol=1.e-10)
        if lab!='nominal' or a==0:
            test=noise.calc(y)
            e3=max(e3,abs(q-test[:,noise.labels.index(lab)]).max())
            nom.append(test[:,0])
        else:nom.append(q)
        now.append(q)
    assert max(e1,e2,e3)<.00001,(e1,e2,e3)
    return old,np.concatenate(now)-np.concatenate(nom),dict(sysvel=e1,variance=e2,grid=e3)
def use_b(m,X,j,full):
    k=m.k;t,extra=fc.info(k)
    p=fc.sky(m,X,j,t)
    vals,err=reduced(k,len(X),t,extra,p,False)
    if full and k=='72946':
        # Change only the common zero-point variance. Templates and
        # wavelength priors are identical for each sensitivity test.
        with np.load(D/'hirise/profile.npz') as lib0:vel,S=fc.profile(lib0,t,90,0,.05,1.,1.)
        y=(p['b']+p['g'][:,None])*.001
        for sig in [0.,3.]:
            q=np.concatenate([fc.integrate(vel,S,y[l:l+2048],p['var'][l:l+2048]*1.e-6,sig,49)for l in range(0,len(X),2048)])
            vals['H_source_'+str(int(sig))]=np.log(q)
        a=min(128,len(X))
        for sig in [0.,1.,3.]:
            test=fc.integrate(vel,S,y[:a],p['var'][:a]*1.e-6,sig,97)
            err=max(err,float(np.max(abs(vals['H_source_'+str(int(sig))][:a]-np.log(test)))))
    if full and k=='4747':vals,_=fc.evidence(k,len(X),t,extra,p)
    return vals,err
def subsets(key,case,src):
    d={b:ends[2:] for b,ends in sb.bands.items() if ends[:2]==(key,case)}
    assert len(d)==(4 if key=='h72946'else 2)
    names=[]
    for f in sorted((O/'rvq').glob(key+'_'+case+'_*.npz')):
        if 'test' in f.stem:continue
        h=read('rvq_rate_'+f.stem)[0]
        if int(h['src'])==src:names.append(f)
    assert len(names)==(4 if key=='h72946' and case=='adapt' else 2)
    return d,names
def complement(names,d,r,lab,m,X,N,rng):
    # Use stored marginal weights, including the proposal volume even
    # when the draw lies outside the orbit or stability prior.
    I=[];Z=[];value=[];den=[];trials=0
    for f in names:
        with np.load(f) as G:
            T=G['sample'];label=list(G['labels'])
            h=label.index(lab);ix=G['sets'][r];A=G['base'][r,:,h]
        n=len(T);p=np.exp(T[:,0]);trials+=n
        ln=T[:,9+r*len(label)+h]
        mask=np.zeros(n,dtype=bool)
        for l,u in d.values():
            here=(p>=l)&(p<u);assert not (mask&here).any()
            mask|=here
        take=~mask&np.isfinite(ln)
        u,=[s for s in read('rvq_rate_'+f.stem)if s['label']==lab and s['link']==['A0','AB_B'][r]]
        assert abs(logsumexp(ln)-logsumexp(A)-float(u['ln']))<1.e-9
        value.append(ln[take]);I.append(ix[take]);Z.append(T[take,:7])
        den.append(logsumexp(A))
    ids=np.concatenate(I);a=np.concatenate(value);Z=np.vstack(Z)
    pk=probability(a);parent=np.bincount(ids,weights=pk)
    ii=resamp(pk,N,rng)
    h=insert(X[ids[ii]],Z[ii],0,m.nw)
    return h,ids[ii],dict(rate=np.exp(logsumexp(a)-logsumexp(den)),
        denom=logsumexp(den)-np.log(trials),trials=trials,parent=ess(parent),largest=parent.max(),
        ess=ess(pk),peak=pk.max(),input='rest')
def band(b,src,j,N,rng,lab):
    p,z=sb.inputA(b,src,j)
    with np.load(p) as F:
        w=probability(F['lw']);ii=resamp(w,N,rng);X=F['x'][ii]
    a,=[x for x in read('abbar_first_'+b+'_'+str(src))if x['label']==lab and x['link']==('A0'if j==1 else 'AB_B')]
    return X,ii,dict(rate=float(a['contribution']),trials=len(w),parent=ess(w),largest=max(w),
           input=b,denom=float(a['LnLow']),numerator=float(a['LnHigh']),overlap=a['overlap'])
def sample_row(m,X,j,ix,rng,noise,lab,info,comp,full):
    t=time.time()
    N=len(X)
    r,q,v=state(m,X,j,noise,lab,(rng.random(N)+rng.permutation(N))/N)
    terms,err=use_b(m,r,j,full)
    old=None
    if lab=='nominal' and comp['input']!='rest':
        old=use_b(m,X,j,False)[0][selected(m.k)]
    # Complement draws are already sampled from the target noise law.
    # Only the baseline and narrow band fits still need this correction.
    logw=q if comp['input']!='rest' else np.zeros(N)
    num=logsumexp(logw)-np.log(N)
    rows=[]
    for label,a in terms.items():
        total=logsumexp(a+logw)-logsumexp(logw)
        b=probability(logw+a);w=np.bincount(ix,weights=b)
        half=[logsumexp(s+y)-logsumexp(y) for s,y in zip(np.array_split(a,4),np.array_split(logw,4))]
        # A quarter is a diagnostic only. Sort order can follow chain weight.
        pred=dict(label=lab,j=j,spec=label,preferred=int(label==selected(m.k)),prob=total,
                  high=num,grid_error=err,component=comp['rate']*np.exp(total),groups=ess(w),top=w.max(),
                  spread=max(half)-min(half),seconds=time.time()-t)
        if old is not None and label==selected(m.k):
            pred['previous']=logsumexp(old)-np.log(N);pred['comparison']=pred['previous']-total
        rows.append(dict(**info,**comp,**v,**pred))
    return rows
def run(token,rep,N,lab,trial,nr,nj):
    src=rep%3
    seed=int.from_bytes(hashlib.sha256(('attach_rv4_'+token+lab+str((rep,N,trial,nr,nj))).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    key,case=token.split('.');m,g=loadmodel(key,case,src)
    noise=Noise(m.d,m.k,nr,nj)
    assert lab in noise.labels
    d,names=subsets(key,case,src)
    info=dict(hd=m.k,key=key,case=case,rep=rep,src=src,seed=seed,n=N,nr=nr,nj=nj,trial=int(trial))
    t=time.time();rows=[]
    print(info,list(d),flush=True)
    for r,j in enumerate((0,2)):
        X,M,W,z=reference(m,g,src,j)
        ix=resamp(W,N,rng)
        for ident in ['base','rest']+list(d):
            if ident=='base':
                x,i,a=X[ix],ix,dict(input=ident,rate=1.,trials=len(X),parent=ess(W),largest=W.max(),denom=0.)
            elif ident=='rest':x,i,a=complement(names,d,r,lab,m,X,N,rng)
            else:x,i,a=band(ident,src,j+1,N,rng,lab)
            # Shuffle order so that quarter splits include the same set of modes.
            draw=rng.permutation(N)
            now=sample_row(m,x[draw],j+int(ident!='base'),i[draw],rng,noise,lab,info,a,lab in ('nominal','both'))
            best,=[u for u in now if u['preferred']]
            rows.extend(now)
            print(j,ident,a['rate'],best['prob'],best['groups'],best['sysvel'],best['grid_error'],time.time()-t,flush=True)
    name=('vrtest' if trial else 'vrjoint')+'_'+TAG(token)+'_'+lab+'_'+str(rep)
    write(name,rows)
    print('verified',name,len(rows),flush=True)
def TAG(s):return s.replace('.','_')
if __name__=='__main__':
    mode,tokens,n,nr,nj,start=sys.argv[1:7]
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    jobs=tokens.split(',')
    r,j=divmod(i,len(jobs));token,lab=jobs[j].split(':')
    run(token,r+int(start),int(n),lab,mode=='test',int(nr),int(nj))

