"""Add resolved velocity information using the same wide orbit as the sky fields.

The K-band markers are tested in differences, so an unknown constant
spectroscopic reference cancels. The H-band velocity profiles are folded
through all template, wavelength and stellar zero-point uncertainties.
Combine distinct spectra at the level of individual sky posterior states.
"""
from velocity_alias import *
from infraprofile import gaia_anchor,locations,profile,integrate,table
import time,hashlib

def info(hd):
    if hd in ('984','4747'):
        rows=table('984_timings.csv' if hd=='984' else '4747_rvB.csv')
        t,y,e=np.array([[float(a[s]) for a in rows] for s in ('mjd','corrected_mps','error_mps')])
        assert hd=='984' or len(rows)==1
        return t,(y,e)
    if hd=='206893':
        k=table('kpic_marks.csv')
        assert len(k)==2
        t,y,s=np.array([[float(a[c]) for a in k] for c in ('mjd_approx','v_rel_mps','sigma')])
        th=locations('sepB')
        assert len(th)==1
        return np.r_[t,th],(y,s)
    if hd=='72946':
        th=locations('apr4')+locations('apr5')
        assert len(th)==2
        return np.array(th),None
    return np.array([]),None

def sky(m,X,j,t):
    h=HOSTS[j]
    if not len(t):return {}
    prediction=[]
    for i in range(0,len(X),512):
        x=X[i:i+512]
        g,v=gaia_anchor(m,x,h)
        R,A,B=predict(m,x,h,t)
        np.testing.assert_allclose(R[:,:,2],B[:,:,2]-A[:,:,2],rtol=1.e-11,atol=1.e-8)
        prediction.append([A[:,:,2],B[:,:,2],g,v])
    a,b,g,var=[np.concatenate(i) for i in zip(*prediction)]
    return dict(a=a,b=b,g=g,var=var)
def gaussian(r,V):return -.5*(r*r/V+np.log(2.*np.pi*V))
def evidence(k,N,t,extra,pred):
    ans={'sky':np.zeros(N)};errors={}
    if not pred:return ans,errors
    a,b,g,var=[pred[word] for word in ('a','b','g','var')]
    if k in ('4747','984'):
        y,s=extra
        for width in [0.,100.,300.,1000.,3000.]:
            # Single observation with a mixture over the possible
            # observation times. Never multiply alternative timestamps.
            y0=b+g[:,None]-y[None]
            V=var[:,None]+width**2+s[None]**2
            ans['catalog_'+str(int(width))]=logsumexp(gaussian(y0,V),axis=1)-np.log(len(t))
    if k=='206893':
        y,s=extra
        for name,v in [('B',b),('rel',b-a)]:
            delta=v[:,1]-v[:,0]-(y[1]-y[0])
            for common in [0.,590.]:
                V=np.sum(s**2+25.**2-common**2)
                assert V>0.
                ans['Kdiff_'+name+'_'+str(int(common))]=gaussian(delta,V)
    if k in ('72946','206893'):
        first=2 if k=='206893' else 0
        with np.load(D/'hirise/profile.npz') as f:
            for tag,cut,noise,amp,width in [('source',90,1.,.05,1.),('strict',97,1.,.05,1.),
                ('cold',90,1.,.05,.2),('soft',90,1.5,.05,1.),('broad',90,1.,.10,1.)]:
                vel,S=profile(f,t[first:],cut,0,amp,width,noise)
                for ref in ([0.,1.,3.,-1.] if tag=='source' else [1.]):
                    name='H_'+tag+'_'+str(int(ref))
                    rv=(b[:,first:]+g[:,None])*.001
                    u=integrate(vel,S,rv,var*1.e-6,ref,49)
                    p=min(N,384)
                    z=integrate(vel,S,rv[:p],var[:p]*1.e-6,ref,97)
                    errors[name]=max(abs(np.log(u[:p]/z)))
                    ans[name]=np.log(u)
                    if k=='206893':
                        for label in (['B_0','B_590','rel_0','rel_590'] if tag=='source' and ref==1. else ['B_0']):
                            combo='HK_'+tag+'_'+str(int(ref))+'_'+label
                            ans[combo]=ans[name]+ans['Kdiff_'+label]
                            errors[combo]=errors[name]
    return ans,errors
def quantiles(o,w,row,level):
    for label in ('m','p','alpha','K','q'):
        for s,x in zip(['05','16','50','84','95','99'],quant(o[label],w,[.05,.16,.5,.84,.95,.99])):
            row[level+label+s]=x
    row[level+'focus']=w@((o['p']>=470.)&(o['p']<=540.))
    row[level+'near277']=w@(abs(o['p']/277.59-1.)<.05)
def analyze(token,r,j,N,tag):
    key,which=token.split('.')
    m,g=loadmodel(key,which,r)
    k=m.k;h=HOSTS[j];t,extra=info(k)
    X,H,W,meta=reference(m,g,r,j)
    seed=int.from_bytes(hashlib.sha256(repr(('resolved_velocity',token,r,j,tag)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    idx=resamp(W,N,rng)
    par,inv=np.unique(idx,return_inverse=True)
    print('start',token,k,h,seed,N,len(par),t,flush=True)
    active=sky(m,X[par],j,t)
    density,err=evidence(k,len(par),t,extra,active)
    w=np.bincount(inv).astype(float);w/=w.sum()
    common=dict(key=key,case=which,hd=k,rep=r,host=h or '0',j=j,n=N,source=meta['seed'],seed=seed,
                tag=tag,distinct=len(par))
    pred=[]
    if active:
        A=active['a'];B=active['b'];G=active['g'][:,None];S=active['var']
        for i,day in enumerate(t):
            p=dict(common,mjd=day,epoch=i,Gaia0=quant(G[:,0],w,.50),Gaia_unc=quant(np.sqrt(S),w,.50))
            for lab,v in [('A',A+G),('B',B+G),('rel',B-A)]:
                for s,y in zip(['05','50','95'],quant(v[:,i],w,[.05,.50,.95])):p[lab+s]=y
            pred.append(p)
    if 'B' in h:
        o=orbit_values(X[par],H[par],h,m.nw,h.index('B'))
        frac=o['m']/H[par,5]
        assert min(frac)>.001-1.e-8 and max(frac)<=.100000001
    output=[];fracrows=[];joint=[]
    for name,f in density.items():
        ell=logsumexp(f+np.log(w))
        score=probability(f+np.log(w))
        row=dict(common,kind=name,ln=ell,ess=ess(score),max_weight=max(score),check=err.get(name,0.))
        if 'B' in h:
            quantiles(o,score,row,'B_')
            if name in ('sky','HK_source_1_B_0','H_source_1','catalog_1000'):
                for prior in ['uniform_log','uniform_mass','beta13','small_q']:
                    if prior=='uniform_log':adj=np.ones(len(score))
                    elif prior=='uniform_mass':adj=frac*np.log(100.)/.099
                    elif prior=='beta13':adj=.8*3.*(1.-o['e'])**2/(1.-.2**3)
                    elif prior=='small_q':adj=(frac<=1./11.)*np.log(100.)/np.log(1000./11.)
                    z=score@adj
                    p=score*adj/z
                    val=dict(common,kind=name,prior=prior,delta=ell+np.log(z),factor=z,
                        ess=ess(p),max_weight=max(p))
                    quantiles(o,p,val,'B_');joint.append(val)
                edges=[.001,.003,.006,.012,.026,.05,.1]
                total=0.
                for a,b in zip(edges,edges[1:]):
                    # The allowed log-period width depends on outer state
                    # and eccentricity, never B fraction at fixed total MB.
                    active=(frac>=a)&(frac<(b if b<.1 else .10000001))
                    f0=np.log(b/a)/np.log(100.)
                    post=score[active].sum();total+=post
                    x=dict(common,kind=name,lo=a,hi=b,prior_fraction=f0,probability=post,
                        delta=ell+np.log(post/f0) if post else -np.inf,ess=ess(score[active]) if post else 0.,
                        largest=max(score[active])/post if post else 1.)
                    fracrows.append(x)
                assert abs(total-1.)<1.e-7
        output.append(row)
    pfx='_'.join([key,which,tag,str(j),str(r)])
    for word,data in [('edges',output),('prior',joint),('fraction',fracrows),('spectra',pred)]:
        if data:write('fldrv_'+word+'_'+pfx,data)
    print('ok',len(output),len(joint),len(fracrows),max(err.values(),default=0.),flush=True)
if __name__=='__main__':
    _,tokens,tag,order=sys.argv
    seq=tokens.split(',');task=int(os.environ['SLURM_ARRAY_TASK_ID'])
    d,i=divmod(task,len(seq));r,j=divmod(d,4)
    analyze(seq[i],r,j,2**int(order),tag)
