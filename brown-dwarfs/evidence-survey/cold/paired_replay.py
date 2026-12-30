"""Replay the identical J1316 draws, restrict the primary alternatives
to a common mass interval, and check the dominant likelihood ratios
against the nonlinear detector intensity at the conditional nuisance mode.
The mode comparison is diagnostic and is never added to the evidence.
"""
from paired_signal import *

def conditional(a,x,j):
    m=a.met;c=a.c
    t=(x@m.K+m.g)@m.V
    e=-(j[:,None]**2/(1.+m.e*j[:,None]**2)*t)@m.V.T
    v=x+e
    b=c.mu-v@c.M.T
    coef=np.c_[b,v]
    linear=a.energy(coef)
    exact=np.array([c.actual(q)for q in coef])
    obj=.5*np.sum((e[:,:c.n]/j[:,None])**2,axis=1)
    assert max(abs(e[:,c.n:]).ravel())<1.e-10
    return dict(fit=linear+obj,actual=exact+obj,shape=np.max(abs(v[:,a.n:]),axis=1),offset=np.max(abs(e),axis=1))
def replay(tag,rep,idx,aid,repeat,level,source='eqMain',pair=None):
    N=1<<level
    x=Pair(rep,N) if pair is None else pair
    assert x.N==N and x.rep==rep
    A=x.a;B=x.b
    src=WIN/source/f'signals_{idx}_{aid}_{rep}.csv'
    refs=rd(src)
    seed=int(refs[0]['realization'])
    assert seed==zlib.crc32(f'link33_{source}_{idx}_{aid}_{rep}_{level}_{repeat}'.encode())
    U=qmc.Sobol(14,seed=seed).random_base2(int(np.log2(N*repeat)))
    vals,l0=x.sky(.15)
    a=params(A,x.da,vals['ma'],aid);b=params(B,x.db,vals['mb'],idx)
    rows=[];details=[]
    for law in ['broad','high']:
        f=defaultdict(list)
        for j,u in enumerate(U.reshape(repeat,N,14)):
            sb=draw(b,u,vals['pi'],law)
            aa=copy(b,a,u,vals['pi'],sb,-b['beta']/a['beta'])
            ia=draw(a,u[:,7:],vals['pi'],law)
            vx=vector(b,sb)
            _,LB=pointing(B,x.y+vx,x.db['j'],x.j)
            for name,o in [('equal',aa),('A',ia)]:
                v=vector(a,o)
                _,LA=pointing(A,x.x+v,x.da['j'],x.i)
                f[name].append(LA-x.la+l0)
                f[name+'_guard'].append(o['guard'])
                f[name+'_mass'].append(o['mp'])
                f[name+'_amp'].append(o['amp'])
                f[name+'_par'].append(o['par'])
            f['B'].append(LB-x.lb+l0)
            f['B_guard'].append(sb['guard'])
            f['B_mass'].append(sb['mp'])
            f['B_par'].append(sb['par'])
        d=records(f)
        prior=np.tile(l0,repeat)
        for site,model in [('equal','photocentre'),('A','independent')]:
            allowed=np.minimum(d[site+'_guard'],d['B_guard'])>=5.
            ref,=[r for r in refs if r['model']==model and r['law']==law and r['rho']=='0.0' and r['limit']=='5.0']
            assert int(ref['used'])==sum(allowed)
            check=max(abs(meanlog(z[allowed])-float(ref[k]))for k,z in [('none',prior),('B',d['B']),(site,d[site])])
            assert check<1.e-8,check
            lab=dict(tag=tag,rep=rep,N=N,repeat=repeat,seed=seed,component=idx,primary=aid,law=law,model=model,replay=check)
            for lim in (500.,80.,30.,13.,8.,5.):
                ok=allowed&(d[site+'_mass']<=lim)&(d['B_mass']<=lim)
                if not np.any(ok):continue
                t=dict(none=prior,B=d['B'],alternative=d[site])
                z=dict(P=d[site+'_par'][:,0]*Y,mA=d[site+'_mass'],mB=d['B_mass'],amp=d[site+'_amp'])
                r=summary(t,z,ok,True)
                rows.append(dict(**lab,lim=lim,**r))
                if lim not in (500.,13.):continue
                ix=np.flatnonzero(ok)
                l=d[site][ix]
                top=ix[np.argsort(-l)[:16]]
                oid=top%N
                xx=x.x[oid];jj=x.da['j'][oid]
                sig=d[site+'_par'][top]
                shift=vector(a,dict(par=sig))
                off=conditional(A,xx,jj)
                on=conditional(A,xx+shift,jj)
                approx=d[site][top]-prior[top]
                full=off['actual']-on['actual']
                err=max(abs(off['fit']-on['fit']-approx))
                assert err<1.e-5,err
                w=np.exp(d[site][top]-logsumexp(l))
                for j,h in enumerate(top):
                    details.append(dict(**lab,lim=lim,rank=j+1,draw=h,weight=w[j],parallax=vals['pi'][oid[j]],P=z['P'][h],
                        mA=z['mA'][h],mB=z['mB'][h],amp=z['amp'][h],ecc=sig[j,1],guard=d[site+'_guard'][h],jitter=jj[j],
                        linear=approx[j],raw=full[j],difference=full[j]-approx[j],maxD=on['shape'][j],maxShift=on['offset'][j],verify=err,
                        **{'p'+str(i):u0 for i,u0 in enumerate(sig[j])}))
                print(idx,aid,law,site,lim,r['alternative']-r['none'],r['alternative_ess'],w[0],approx[0],full[0],flush=True)
    path=WIN/tag;path.mkdir(exist_ok=True)
    name=f'{idx}_{aid}_{rep}.csv'
    save(path/f'restrict_{name}',rows);save(path/f'dominant_{name}',details)
if __name__=='__main__':
    tag,targets,primaries,level,repeat=sys.argv[1:6]
    grid=list(product(map(int,targets.split(',')),map(int,primaries.split(','))))
    rep,k=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(grid))
    replay(tag,rep,*grid[k],int(repeat),int(level))
