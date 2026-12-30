"""Predict the Gaia windows and forced optical photometry at TESS times.

All times are conditional on a particular local TESS solution. No TESS
significance enters the sky likelihood. Optical terms are evaluated on
the same ephemeris realization as the orbit before any marginalization.
The matched-host experiment uses times alone, with no attribution of
the missing optical light to either component in advance.
"""
from dip_marginal import *
import forced_posterior as opt
from functools import lru_cache

LOG2=np.log(2.)
def logcosh(x):return np.logaddexp(x,-x)-LOG2
@lru_cache(None)
def make_clock(code,site,shape,ns):
    name=f'{code}_{site}_{shape}'
    with np.load(WIN.parent/'ffi/tessLocal'/(name+'.npz'))as f:T=f[ns].copy()
    assert T.shape==(8192,5)
    C=[]
    for src,b in [('fiveColors','zi'),('allRed','zr')]:
        g=opt.prepare(src,b,'B','main','default');C.append(opt.predict(g,T)[0])
    h,k,*_=sum(C).T
    sd=1./np.sqrt(k+400.);v=h*sd
    Q={'time':np.zeros(len(h)),
       'free':np.log(40.*sd)+v*v*.5+opt.log_ndtr(v),
       'flux':(T[:,4]/24.)*(h-.5*k*(T[:,4]/24.))}
    return T,Q
def signal(o,node,par,mass,P0,T0,e,equiv=1.):
    n=len(P0)
    tcb=P0/(1.-LB)
    phase=(.5+(Tref-T0)/P0+.5)%1.-.5
    v=np.c_[np.zeros(n),np.full(n,.5),np.full(n,.75),node,phase+.5]
    r=orbit(o,tcb,v,par,mass,ecc=np.full(n,e),scale=equiv)
    a=(o['host']/J*(tcb/Y)**2)**(1./3.)
    r['K']=2.*np.pi*a*149597870700./(tcb*86400.)*(mass/o['host'])/np.sqrt(1.-e*e)
    r.update(Tc=T0,period=P0,axis=a,scale=o['host'])
    return r
def coeff(u,x,j,idx,delta,zero,l0):
    z1,l1=pointing(u,x+delta,j,idx)
    zn,ln=pointing(u,x-delta,j,idx)
    assert np.max(abs((z1+zn)*.5-zero))<2.e-7
    return z1-zero,(l1-ln)*.5,(l1+ln)*.5-l0
def clean(d,rho,zero,A,B,proposal):
    x,q,h=A;y,v,g=B
    zu,zv=d.za,d.zb
    ans=dict(A=(q,h),B=(v,g))
    if rho:
        r,s=[rho.solve(zu+sign*x,zv)-zero for sign in (1.,-1.)]
        t,u=[rho.solve(zu,zv+sign*y)-zero for sign in (1.,-1.)]
        ans.update(A=(q+.5*(r-s),h+.5*(r+s)),B=(v+.5*(t-u),g+.5*(t+u)))
        diff=cross(rho,y)
        # Separate the state-only linear term in B from the part
        # depending on the new stellar proposal. The B covariance term
        # is quadratic in zv + y, with both linear and square terms in y.
        mix=np.einsum('ij,ij->i',zu,diff)
        extra=np.einsum('ijk,jk->ij',proposal,diff)
        linear=ans['B'][0]-mix
        assert max(abs(extra[0]+linear-v-(rho.solve(proposal[0],zv+y)-rho.solve(proposal[0],zv)-
                 (ans['B'][1]-g))))<1.e-6
        ans['change']=linear[None,:]+extra
    return ans
def concentration(logs,inv):
    L=logsumexp(logs);assert np.isfinite(L)
    w=np.exp(logs-L)
    groups=[w]+[np.bincount(i,weights=w)for i in inv]
    return L,min(1./(v@v)for v in groups),max(max(v)for v in groups),w
def stars(rep,na,nb,tag,la):
    N=8192
    seed=zlib.crc32(f'J1316_{rep}_{nb}_{na}_{la}'.encode())
    rng=np.random.default_rng(seed)
    samples=qmc.Sobol(9,seed=seed).random_base2(13+la).reshape(1<<la,N,9)
    arc=empirical('a1','leave',1.)[0]
    d=Pair(rep,N=N,primary=arc,src='vrState')
    s,k=d.sky(.15);a=params(d.a,d.da,s['ma'],na);b=params(d.b,d.db,s['mb'],nb)
    c=Coupling(d,.6);err=c.test(d)
    zb=c.solve(d.za,d.zb)
    m=len(samples);mat=np.empty((m,N,d.za.shape[1]))
    z=np.empty((2,m,N));prior=np.empty((m,N));check=np.zeros(3)
    for j,u in enumerate(samples):
        rng.shuffle(u)
        r,w=design(u,np.ones(N));p=draw(a,r,s['pi'],'high')
        check+=np.r_[sum(w),w@r[:,0],w@r[:,1]]/(m*N)
        xx=vector(a,p);za,lik=pointing(d.a,d.x+xx,d.da['j'],d.i)
        good=p['guard']>=5.
        prior[j]=np.where(good,np.log(w),-np.inf)
        z[0,j]=prior[j]+k+lik-d.la
        z[1,j]=z[0,j]+c.solve(za,d.zb)
        mat[j]=za
        if j==0:one=(xx,lik)
    assert max(abs(check-[1.,.5,.5]))<.001
    logp=logsumexp(prior,axis=0)-np.log(m)
    known=np.array([k,k+zb]);withA=logsumexp(z,axis=1)-np.log(m)
    meta=dict(tag=tag,rep=rep,seed=seed,primary=na,component=nb,ns=N,nstar=m,pointing=err,state=d.err,
              check=max(abs(check-[1.,.5,.5])))
    return d,s,k,a,b,c,zb,logp,known,z,mat,one,withA,meta
def geometry(st,code,site,shape,ns,e,nbeta,masses):
    d,s,k,a,b,c,Z,logp,known,z,mat,one,withA,meta=st
    ratio=-b['beta']/a['beta']
    scaled=(a['host']/b['host'])**(2./3.)*abs(ratio)
    n=len(k);m=len(mat)
    seed=zlib.crc32(f"node_{meta['rep']}_{meta['primary']}_{meta['component']}_{code}_{shape}".encode())
    rng=np.random.default_rng(seed)
    T,Q=make_clock(code,site,shape,ns)
    # Use a randomized regular stratification over the half-circle with
    # the two antipodal values integrated exactly at every point.
    base=rng.random(n);grid=1<<nbeta
    assert grid>=2
    assert len(T)==n
    lab=dict(**meta,clock=code,site=site,shape=shape,noise=ns,e=e,tseed=seed,nnode=grid*2)
    start=time.perf_counter();err=0.;eq=0.
    cache=defaultdict(list);qa=defaultdict(list)
    for j in range(grid):
        theta=.5*((base+j/grid)%1.)
        ix=rng.permutation(n)
        period,epoch,width,ing,depth=T[ix].T
        t=signal(b,theta,s['pi'],np.ones(n),period,epoch,e)
        u=signal(a,theta,s['pi'],scaled,period,epoch,e,ratio)
        eq=max(eq,verify(a,b,u,t))
        assert min(b['host'])>2. and min(a['host']/scaled)>2.
        # Check whether the entire timing grid is on the same side
        # of the stability and minimum-pericentre screens. If so the
        # timing distribution is independent of the base sky model.
        def limits(v,host):
            guard=v['guard']*(period/np.mean(period))**(2./3.)
            axis=v['axis']*(np.mean(period)/period)**(2./3.)
            return [(guard>=5.*(p/np.mean(period))**(2./3.))&
                    (axis*(p/np.mean(period))**(2./3.)*(1.-e)>=3.*RJ) for p in [min(period),max(period)]]
        gmin,gmax=limits(t,b['host'])
        # Orbit multiplies the Thiele-Innes coefficients by a scalar
        # mass; the image log likelihood at fixed state is quadratic.
        x=vector(a,u);y=vector(b,t)
        A=coeff(d.a,d.x,d.da['j'],d.i,x,d.za,d.la)
        B=coeff(d.b,d.y,d.db['j'],d.j,y,d.zb,d.lb)
        co=[clean(d,None,np.zeros(n),A,B,None),clean(d,c,Z,A,B,mat)]
        if j==0:
            # Exact timings must reproduce the original circular or
            # apocentre code, with the same unit mass and node.
            ctrl=event(b,np.c_[theta,theta,theta],s['pi'],np.ones(n),'apocentre' if e else 'circular')
            nom=signal(b,theta,s['pi'],np.ones(n),np.full(n,P14),np.full(n,E14),e)
            assert max(abs(ctrl['par']-nom['par']).ravel())<1.e-6
        for mass in masses:
            allow=(mass<.5*b['host'])&(t['guard']>=5.)&np.isfinite(logp)
            common=allow&(mass*scaled<=13.)&(mass*scaled<.5*a['host'])&(u['guard']>=5.)
            assert np.array_equal(gmin,gmax) and np.all(gmin==(t['guard']>=5.))
            qa[mass].append(np.column_stack([t['K']*mass,t['amp']*mass,t['axis'],width*24.,period,depth]))
            shared=np.where(common,0.,-np.inf)
            valid=np.where(allow,logp,-np.inf)
            if mass in (1.,13.)and j==0:
                for sign in (1.,-1.):
                    Y=d.y+sign*mass*y
                    Y2=d.x+sign*mass*x
                    Db,Lb=pointing(d.b,Y,d.db['j'],d.j)
                    Da,La=pointing(d.a,Y2,d.da['j'],d.i)
                    for group,model,raw,adj in [('A',Da,La-d.la,c.solve(Da,d.zb)),('B',Db,Lb-d.lb,c.solve(d.za,Db))]:
                        vx,vy=co[1][group]
                        err=max(err,max(abs(raw+adj-Z-sign*mass*vx-mass*mass*vy)))
                    for i in (0,76):
                        chk=direct(d.a,d.b,d.x[i]+one[0][i],Y[i],d.da['j'][i],d.db['j'][i],.6,d.i,d.j)
                        pp=one[1][i]+d.lb[i]+c.solve(mat[0],d.zb)[i]+sign*mass*co[1]['change'][0,i]+mass**2*co[1]['B'][1][i]
                        err=max(err,abs(chk-pp))
                assert err<1.e-5,err
            for q,rec in enumerate(co):
                vx,vy=rec['B'];alpha,beta=rec['A']
                AA=logcosh(mass*alpha)+mass*mass*beta
                BB=logcosh(mass*vx)+mass*mass*vy
                if q==0:delta=BB
                else:
                    delta=logsumexp(z[q]+logcosh(mass*rec['change']),axis=0)-np.log(m)-withA[q]+mass*mass*vy
                    delta[~np.isfinite(withA[q])]=0.
                # Log likelihoods for the restricted comparison and
                # for each of the independent four hypotheses.
                for name,v in [('p',shared),('s',known[q]+shared),('a',known[q]+AA+shared),('b',known[q]+BB+shared)]:
                    cache[mass,q,'match',name].append(v)
                for label,weight in Q.items():
                    adj=weight[ix]
                    for name,v in [('p',valid),('s',known[q]+valid),
                                 ('a',np.where(allow,withA[q],-np.inf)),('b',known[q]+BB+valid),
                                 ('ab',np.where(allow,withA[q]+delta,-np.inf))]:
                        cache[mass,q,label,name].append(v+adj)
        print(code,shape,e,j,round(time.perf_counter()-start,1),err,flush=True)

    out=[]
    for mass in masses:
        X=np.stack(qa[mass])
        for iq,rho in enumerate((0.,.6)):
            for key in ('time','free','flux','match'):
                target=key!='match';opts=['s','a','b']+(['ab']if target else [])
                wgt=np.stack(cache[mass,iq,key,'p'])
                rows=dict(**lab,rho=rho,mass=mass,weight=key,checksky=err,match_error=eq,
                         allowed=np.mean(np.isfinite(wgt)),optical=1.)
                if key in Q:rows['optical']=np.mean(np.exp(Q[key]))
                cnt=np.sum(np.isfinite(wgt))
                rows.update(prior=0.,use=int(cnt))
                if cnt==0:
                    assert not target
                    out.append(rows);continue
                norm=logsumexp(wgt)-np.log(grid)
                inv=(d.da['orig'],d.db['orig'])
                row=rows;row['prior']=np.exp(norm)
                for col in opts:
                    L=np.stack(cache[mass,iq,key,col])
                    val,ess,peak,w=concentration(logsumexp(L,axis=0)-np.log(grid),inv)
                    row[col]=val-norm;row[col+'_ess']=ess;row[col+'_peak']=peak
                    # The even nodes and their antipodes form a complete
                    # independently usable half-density timing grid.
                    row[col+'_even']=logsumexp(L[::2])-logsumexp(wgt[::2])
                    if col=='b' and target:
                        weights=np.exp(L.ravel()-logsumexp(L))
                        for i,lab0 in enumerate(['K','amp','axis','width','period','depth']):
                            qstats(row,lab0,X[:,:,i].ravel(),weights)
                out.append(rows)
    return out
def main():
    tag,la,lb,plans,fields,ns=sys.argv[1:7]
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));rep,num=divmod(i,4)
    nb,na=list(product((1,2),repeat=2))[num]
    st=stars(rep,na,nb,tag,int(la))
    out=[]
    for key in plans.split(','):
        clock,site,shape=key.split('_')
        for e in [0.,.69]:
            out.extend(geometry(st,clock,site,shape,ns,e,int(lb),list(map(float,fields.split(',')))))
    dest=WIN/tag;dest.mkdir(exist_ok=True,parents=True)
    save(dest/f'j_{i:02d}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    print('done',len(out))
if __name__=='__main__':main()

