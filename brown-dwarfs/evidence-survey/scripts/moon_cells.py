"""Simultaneous sky and spectral constraints from the no-moon side.

Regenerate the exact proposals from moon_integral, without drawing from a
higher-dimensional fit. Evaluate the distinct velocity measurements at the
translated state (including the Gaia RVS anchor). Mass-period bins are
independent log-uniform hypotheses. A draw outside the common physical
support is assigned zero weight. Report its expected admissible fraction
at the *low* model separately. Restricted B mass-fraction experiments retain
the conditional, Hill-limited period prior.
"""
from moon_integral import *
import field_companion as fc
import csv

periods=[10.,30.,60.,130.,260.,400.,650.,1000.]
masses=[.03,.10,.30,.60,1.,1.8,3.,5.,9.]
def reduced(k,N,t,extra,P,check):
    usable={'sky':np.zeros(N)}
    if not P:return usable,0.
    a,b,mu,var=[P[c] for c in ['a','b','g','var']]
    if k in ('4747','984'):
        y,s=extra
        v=var[:,None]+1000.**2+s[None]**2
        usable['catalog_1000']=logsumexp(fc.gaussian(b+mu[:,None]-y[None],v),axis=1)-np.log(len(t))
    else:
        first=2 if k=='206893' else 0
        assert k in ('206893','72946')
        with np.load(D/'hirise/profile.npz') as f:tw,score=fc.profile(f,t[first:],90,0,.05,1.,1.)
        rv=(b[:,first:]+mu[:,None])*.001
        L=np.concatenate([fc.integrate(tw,score,rv[i:i+2048],var[i:i+2048]*1.e-6,1.,49) for i in range(0,N,2048)])
        usable['H_source_1']=np.log(L)
        if k=='206893':
            y,s=extra
            for name,speed in [('B',b),('rel',b-a)]:
                u=speed[:,1]-speed[:,0]-(y[1]-y[0])
                for common in ([0.,590.] if name=='B' else [0.]):
                    key=name+'_'+str(int(common))
                    w=fc.gaussian(u,np.sum(s**2+25.**2-common**2))
                    if key=='B_0':usable['Kdiff_'+key]=w
                    usable['HK_source_1_'+key]=w+usable['H_source_1']
    if check:
        n=min(N,128)
        other,err=fc.evidence(k,n,t,extra,{c:q[:n] for c,q in P.items()})
        for name,arr in usable.items():np.testing.assert_allclose(arr[:n],other[name],atol=1.e-10)
        return usable,max(err.values(),default=0.)
    return usable,0.

def recover(token,tag,r,j,limit=0):
    key,case=token.split('.');m,g=loadmodel(key,case,r);k=m.k
    name='_'.join([key,case,tag,str(r),str(j)])
    with (D/'tables'/('msum_'+name+'.csv')).open() as q:
        f,=[a for a in csv.DictReader(q) if a['band']=='all']
    path,a=list(list_results(k,j,[g]))[r]
    N=int(f['n']);seed=int(f['seed']);h=HOSTS[j]
    assert int(f['src'])==a['seed'] and f['hd']==k and int(a['task'])==5*r+j
    with np.load(path) as F:
        rng=np.random.default_rng(seed)
        ii=resamp(probability(F['lw']),N,rng)
        X,U,M=F['x'],F['u'],F['meta']
        plan=Shift(m,h,F['chart'],a['scale'],f['law'])
        draws=qmc.Sobol(8,scramble=True,seed=rng).random_base2(int(np.log2(N)))
        ch=np.searchsorted(np.cumsum(plan.mix),draws[:,7])
    with np.load(O/'moons'/(name+'.npz')) as z:
        np.testing.assert_array_equal(ii,z['i0']);np.testing.assert_array_equal(ch,z['choice'])
        A=z['forward']
    np.testing.assert_allclose(np.exp(logsumexp(A[:,0])-np.log(N)),float(f['IS']),rtol=1.e-10)
    if limit:
        N=limit;ii=ii[:N];A=A[:N];ch=ch[:N]
    live=np.isfinite(A[:,0]);r0,back=np.unique(ii,return_inverse=True)
    t,extra=fc.info(k)
    low,err0=reduced(k,len(r0),t,extra,fc.sky(m,X[r0],j,t),True)
    high={a:np.zeros(N) for a in low}
    win=np.zeros(N);test=0.
    for i in range(0,N,2048):
        sel=slice(i,i+2048);idx=ii[sel];choice=ch[sel];good=live[sel]
        u=insert(U[idx],draws[sel,:7],len(h),m.nw)
        q=plan.q
        if i==0:
            y=plan.evaluate(u,X[idx],True,choice,True)
            np.testing.assert_allclose(y,A[sel],atol=2.e-6,rtol=1.e-8)
        D0=plan.plan(u)[choice,np.arange(len(u))]
        Y=insert(X[idx]+D0,plan.z+plan.w*draws[sel,:7],len(h),m.nw)
        if not np.any(good):continue
        # Hill support depends on the translated wide state.
        ll,MM=m.batch(Y,h+'B')
        np.testing.assert_array_equal(good,ll>-1.e90)
        M1=MM[good]
        w=logwidth(M1,Y[good,q+2],False,m.known)
        assert w.min()>0. and np.min(w-np.log(A[sel][good,2]/10.))>-1.e-8
        np.testing.assert_allclose(M1[:,5]*A[sel][good,3],A[sel][good,5],atol=2.e-9)
        win[sel][good]=w
        if len(t):
            post=fc.sky(m,Y[good],j+2,t)
            ev,err=reduced(k,int(good.sum()),t,extra,post,i==0)
            test=max(test,err)
            for c in low:high[c][sel][good]=ev[c]
        if (i+2048)%32768==0:print('processed',name,i+2048,time.time()-tic,flush=True)
    W0=logwidth(M[ii],A[:,4],False,m.known)
    assert np.min(W0)>0.
    head=dict(key=key,case=case,hd=k,tag=tag,rep=r,j=j,link=f['link'],seed=seed,n=N,src=a['seed'],
        check=max(test,err0),test=int(bool(limit)))
    data=[];parameters=[];index=back.ravel();wsave={}
    # Proposal draws are uniform in (ln P,ln q). No probability
    # renormalization by the number of accepted draws is needed.
    g0=live;ln100=np.log(100.)
    supported=np.log(A[:,2]/10.)<=W0
    nullmass=M[ii,5]*A[:,3]
    for c,w0 in low.items():
        lowLL=w0[index];d=logsumexp(lowLL)
        orig=np.exp(lowLL-d)
        logw=A[:,0]+high[c]-d
        wsave[c]=logw
        if c=='sky' and not limit:assert abs(np.exp(logsumexp(logw))-float(f['IS']))<1.e-8
        base=dict(head,velocity=c,reference=d-np.log(N),eff0=ess(np.bincount(ii,weights=orig)))
        def report(kind,L,H,lo,hi,lp=0.):
            sel=np.isfinite(H)
            val=logsumexp(H)
            v=0. if not np.any(sel) else np.exp(val)
            pw=np.exp(H[sel]-val) if np.any(sel) else np.zeros(0)
            parents=np.bincount(ii[sel],weights=pw)
            eff=ess(pw) if len(pw) else 0.
            pe=ess(parents) if len(pw) else 0.
            row=dict(base,kind=kind,mlo=lo,mhi=hi,plo=lp[0] if lp else 10.,phi=lp[1] if lp else 1000.,
                BF=v,support=float(L),n_used=int(sel.sum()),ess=eff,parent_ess=pe,peak=pw.max(initial=0.),
                parent_peak=parents.max(initial=0.),weak=int(pe<100. or parents.max(initial=0.)>.05))
            data.append(row)
            return row
        full=report('complete',1.,logw,0.,0.)
        # q-only comparisons use the original normalized conditional
        # period prior, and can each be used as a separate hypothesis.
        for l,h1 in zip(edges,edges[1:]):
            q=(A[:,3]>=l)&(A[:,3]<h1)
            val=np.where(q,logw+np.log(ln100/np.log(h1/l)),-np.inf)
            report('fraction',1.,val,l,h1)
        # Remove the original period renormalization for independent
        # physical bins. The aperture remains a zero-likelihood veto.
        flat=np.full(N,-np.inf)
        flat[g0]=logw[g0]+np.log(win[g0]/ln100)
        for lowM,upM in list(zip(masses,masses[1:]))+[(.3,1.),(.03,.3),(1.,3.)]:
            mass=(A[:,5]>=lowM)&(A[:,5]<upM)
            priorM=(nullmass>=lowM)&(nullmass<upM)
            for l,h1 in list(zip(periods,periods[1:]))+[(10.,40.),(10.,1000.)]:
                P=(A[:,2]>=l)&(A[:,2]<h1)
                C=ln100**2/(np.log(upM/lowM)*np.log(h1/l))
                val=np.where(mass&P,flat+np.log(C),-np.inf)
                support=C*orig[priorM&P&supported].sum()
                report('physical',support,val,lowM,upM,(l,h1))
        for name0 in ('log','mass','eccentricity'):
            f0=np.ones(N)
            if name0=='mass':f0=ln100*A[:,3]/.099
            if name0=='eccentricity':f0=3.*.8*(1.-A[:,4])**2/(1.-.2**3)
            lw=logw+np.log(f0);p=probability(lw)
            row=dict(base,law=name0,BF=np.exp(logsumexp(lw)),ess=ess(p),peak=p.max(),
                     parent_ess=ess(np.bincount(ii,weights=p)))
            for col,label in enumerate(['P','q','e','mass','alpha','K'],2):
                for suffix,u in zip(('05','16','50','84','95','99'),quant(A[:,col],p,[.05,.16,.5,.84,.95,.99])):
                    row[label+suffix]=u
            parameters.append(row)
    head0=('pilot_' if limit else '')+name
    dest=O/'moons'/('vel_'+head0+'.npz')
    np.savez_compressed(dest,**wsave,logspan=win,lowspan=W0,lowmass=nullmass)
    write('mcell_'+head0,data);write('mquant_'+head0,parameters)
    print('cells',len(data),'max quadrature error',test,err0,'runtime',time.time()-tic,flush=True)
if __name__=='__main__':
    tic=time.time()
    _,tokens,tag,limit=sys.argv
    seq=tokens.split(',');i=int(os.environ['SLURM_ARRAY_TASK_ID'])
    p,ix=divmod(i,len(seq));r,j=divmod(p,2)
    recover(seq[ix],tag,r,j,int(limit))

