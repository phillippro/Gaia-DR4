"""Joint motion of HD 4747 B on two nights, before using either position.

Marginalize positive amplitudes separately on both dates. Compute the full
cross-correlation of two normalized sky grids on a common tangent plane.
No Gaussian position fits or published offsets enter either surface.
The reference displacement was forecast with both dates and 2023 omitted.
Only that motion is fixed. An arbitrary common position integrates out.
"""
from modes import *
from scipy.signal import fftconvolve
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
D0=OUT.parents[1]
pair=['59802','59804']
def map_image(night,index,delta,N,tag):
    variant,s=model('4747',night,index)
    info=read(OUT/('solutions_%s_%s.csv'%(night,variant)))[0]
    dof=2*sum(t.n-t.Q.shape[1]//2 for t in s.r)-len(s.labels)-2
    v=max(1.,(s.total-float(info['gain']))/dof)
    options={name:(a,w) for name,a,w in spec('4747',v) if name in ['main','hot','quoted']}
    h=70./N
    grid=(np.arange(N)+.5)*h-35.
    b=np.empty((len(options),N*N))
    for lo in range(0,N*N,1536):
        hi=min(lo+1536,N*N);idx=np.arange(lo,hi)
        pts=np.c_[grid[idx%N],grid[idx//N]]+s.origin+delta
        a,c=totals(s,pts)
        assert (c>0.).all() and np.isfinite(a).all()
        for i,(k,(scale,var)) in enumerate(options.items()):
            b[i,lo:hi]=logbf(a,c,scale,var)
    print(tag,night,variant,b.max(1),flush=True)
    return s.origin,b.reshape(-1,N,N),grid,options
def spread(logp):
    w=np.exp(logp-logsumexp(logp))
    n=len(w);a=max(10,n//70)
    return w,1.-w[a:-a,a:-a].sum()
def point(z,pos,xgrid):
    j,i=np.unravel_index(np.argmax(z),z.shape)
    p=pos+np.array([xgrid[i],xgrid[j]])
    return p
def convolve(a,b,h):
    k=fftconvolve(b,a[::-1,::-1],mode='full')
    n=len(a)-1
    assert abs(k[n,n]-(a*b).sum())<1.e-11
    assert k.min()>-1.e-11 and abs(k.sum()-1.)<1.e-8
    k=np.maximum(0.,k);k[k<1.e-15*k.max()]=0.;k/=k.sum()
    return k
def integrate(k,h,s):
    n=(len(k)-1)//2
    # A Gaussian distribution of the *difference* of calibration offsets.
    t=np.arange(-n,n+1)*h
    def ww(a):
        w=np.exp(-.5*(t/a)**2)
        return w/(w.sum()*h)
    H=np.array([ww(float(a)) for a in s])
    return (H*(H@k)).sum(1)
def run(task):
    v,N=[(0,1120),(0,1400),(1,875),(4,875),(5,875),(6,875),(11,875),(13,875),
        (2,875),(3,875),(15,875),(10,875),(18,875),(19,875)][task]
    t=time.time();tag='twin_%02d'%task
    r=read(D0/'results'/'kinematic_checks.csv')[0]
    bound=float(read(D0/'results'/'kinematics.csv')[0]['total_max'])
    move=np.array([float(r['blind_dE']),float(r['blind_dN'])])
    label=variants()[v][0]
    cen,A,g,opts=map_image(pair[0],v,np.zeros(2),N,tag)
    mid,B,y,other=map_image(pair[1],v,move,N,tag)
    np.testing.assert_allclose(mid,cen)
    np.testing.assert_allclose(g,y)
    assert list(opts)==list(other)
    out=[];record=[]
    h=70./N
    nodes,w=leggauss(72)
    sizes=.06*np.exp((nodes+1.)*.5*np.log(100.))
    fixed=np.array([.06,.10,.15,.25,.50,.75,1.,1.5,2.,3.,4.,5.,6.])
    for j,name in enumerate(opts):
        a,edge1=spread(A[j]);b,edge2=spread(B[j]);tied,edge3=spread(A[j]+B[j])
        k=convolve(a,b,h)
        axis=np.arange(-N+1,N)*h
        def probability(d,r):
            u=np.flatnonzero(abs(axis+d[0])<r);v=np.flatnonzero(abs(axis+d[1])<r)
            sel=(axis[u][None,:]+d[0])**2+(axis[v][:,None]+d[1])**2<=r*r
            return k[np.ix_(v,u)][sel].sum()
        Z0=(a*b).sum()/h**2
        assert Z0>0.
        ln=logsumexp(A[j]+B[j])-logsumexp(A[j])-logsumexp(B[j])-2.*np.log(h)
        np.testing.assert_allclose(np.log(Z0),ln,atol=1.e-8)
        q=integrate(k,h,np.r_[fixed,sizes])
        M=q[len(fixed):]*w*.5;avg=M.sum();M/=avg
        pos=point(tied,cen,g);p0=point(A[j],cen,g);p1=point(B[j],cen+move,g)
        r=point(k,move,axis)
        u=dict(task=task,variant=label,prior=name,n=N,step=h,variance1=opts[name][1],variance2=other[name][1],
             moveE=move[0],moveN=move[1],bound=bound,peak_delta=norm(p1-p0),grid_dE=r[0],grid_dN=r[1],
             tied_E=pos[0],tied_N=pos[1],l_max_loss=A[j].max()+B[j].max()-(A[j]+B[j]).max(),
             ln_predictive=ln,ln_relaxed=np.log(avg),ln_tied_over_relaxed=ln-np.log(avg),edge=max(edge1,edge2,edge3),
             fraction_possible=probability(move,bound),response_05=probability(move*0.,.5),response_10=probability(move*0.,1.),
             s_gt1=M[sizes>1.].sum(),s_gt2=M[sizes>2.].sum())
        for c,m in zip(['16','50','84'],np.interp([.16,.5,.84],M.cumsum()-.5*M,sizes)):u['sig'+c]=m
        for s,z in zip(fixed,q[:len(fixed)]):record.append(dict(task=task,variant=label,prior=name,sd=s,
               density=z,ln_over_tied=np.log(z)-ln))
        out.append(u)
        if task==0 and name=='main':
            # A numerical visualization only, retain the axes in mas.
            extent=round(13/h);sl=slice(N-1-extent,N+extent)
            np.savez_compressed(OUT/'twin_maps.npz',shift=move,origin=cen,axis=axis[sl],motion=k[sl,sl],
                grid=g[::3],one=A[j,::3,::3],two=B[j,::3,::3])
        print(tag,name,np.round([u['l_max_loss'],u['ln_tied_over_relaxed'],u['fraction_possible'],u['edge']],6),time.time()-t,flush=True)
    save(tag,out);save('twin_sensitivity_%02d'%task,record)
if __name__=='__main__':run(int(sys.argv[1]))
