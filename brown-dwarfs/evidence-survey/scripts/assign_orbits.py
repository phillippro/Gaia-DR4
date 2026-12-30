"""Swap the host of each identical apparent orbit and evolve both
systems. This is a finite-time diagnostic of the geometric restriction.
The parent distribution is the observational fit, never a formation prior.
"""
from assign_temper import *
import dynamics as nb
def planes(z):
    return np.cross(z[:3],z[3:])
def mutual(u,v):
    return np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v),-1.,1.)))
def load_source(window,source,idx,n,rng):
    path,z,m=access(which,idx)
    v,x,f,chart=draw(path,n,rng)
    fit=Pair(m,sample.Posterior(m,'',z['scale'],chart=chart),window,{'A':15,'B':0,'null':0}[source])
    U=insert(v,rng.uniform(size=(n,7)),0,m.nw)
    dx=0.
    if source!='null':U,_,dx=fit.reverse(idx,n,rng)
    tests=fit.check(U)
    _,x,B,M,N=fit.evaluate(U,0,1,True)
    f,pa,pb,L=support(B,N,m.nw,window)
    A=B.copy();A[:,m.nw+1]+=np.log(L)
    pin(m,0,0)
    sa,qa=m.batch(A,'A')
    sb,qb=m.batch(B,'B')
    assert np.max(abs(qa[:,10]-qb[:,10]))<1.e-7
    np.testing.assert_allclose(qa[:,8],qb[:,8])
    q=qb[:,9]/qb[:,5]
    return m,A,B,qa,qb,pa,pb,L,q,tests,dx
def run(window,source,k,n,cycles,trial):
    start=time.time()
    seed=int.from_bytes(hashlib.sha256(f'pair8_{TAG}_{window}_{source}_{k}_{cycles}'.encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    m,A,B,T,U,pa,pb,L,q,checks,dx=load_source(window,source,k%2,n,rng)
    take=[]
    for i in range(n):
        a,b=A[i],B[i]
        wide,c,MA,MB,MC,pi=unp(a[:m.nw])
        satellite=nb.relative(b[m.nw:m.nw+7],MB/MJ,m.t0-m.ref,'B')
        planet=nb.relative(a[m.nw:m.nw+7],MA,m.t0-m.ref,'A')
        diff=abs(satellite*q[i]+planet*T[i,9]/(MJ*MA)).max()
        assert diff<2.e-9
        # Match the full projected two-coordinate curve at the actual
        # B-image dates before allowing the two hierarchies to interact.
        u=m.predict(a[:m.nw+7],'A')[0]
        v=m.predict(b[:m.nw+7],'B')[0]
        t=abs((u-v)[m.icol].reshape(-1,2)[m.d['bb']]).max()
        assert t<2.e-7
        r=dict(key=key,case=which,window=window,source=source,rep=k,trial=i,seed=seed,
            planned_cycles=cycles,P=T[i,8],q=q[i],mA=T[i,9],mB=U[i,9],alpha=T[i,10],
            ecc=b[m.nw+2],aB=T[i,0],eB=T[i,1],ac=T[i,2],ec=T[i,3],limitA=pa[i],limitB=pb[i],
            geomA=int(T[i,8]<=pa[i]),geomB=int(U[i,8]<=pb[i]),
            relA=mutual(planes(c),planes(planet)),relB=mutual(planes(wide),planes(satellite)),
            vector_check=diff,sky_check=t,inversion=dx,**checks)
        for host,x,o in (('A',a,T[i]),('B',b,U[i])):
            y=nb.run_one(m,x,host,o,cycles,checks=16*cycles,cap=30000)
            r.update({host+'_'+label:val for label,val in y.items()})
            if i==0 or trial:
                u=nb.run_one(m,x,host,o,cycles,epsilon=1.e-11,checks=16*cycles,cap=30000)
                r[host+'_fine']=u['status'];r[host+'_fine_error']=u['de']
            # Repeat the initial osculating comparison with a short span.
            if cycles>3:
                zz=nb.run_one(m,x,host,o,3,checks=48,cap=30000)
                r[host+'_short']=zz['status']
        take.append(r)
        if i%30==0:print(window,source,k,i,r['A_status'],r['B_status'],time.time()-start,flush=True)
    code='tsmoke_' if trial else 'tdynamics_'
    write(code+f'{TAG}_{window}_{source}_{cycles}_{k}',take)
    print(len(take),time.time()-start,flush=True)
if __name__=='__main__':
    assert key=='archive206'
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    win=sys.argv[3].split(',');keys=['null','A','B']
    a,i=divmod(ix,len(keys));rep,j=divmod(a,len(win))
    run(win[j],keys[i],rep+int(sys.argv[6]),int(sys.argv[4]),int(sys.argv[5]),task=='test')
