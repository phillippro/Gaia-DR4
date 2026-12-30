"""Cross independent stellar orbits with the measured transit timing.

Each stored joint astrometry state enters once in the diagnostics.
Average over independent draws of A and over nodes of B *within* a
state. Compare with the earlier one-draw-per-pair calculation. Adjust
the planetary period and mass proposal by its full mixture density.
"""
from dip_astrom import *
def cross(c,y):
    out=np.zeros_like(y)
    if c.rho:
        for ix,ai,U,V in c.level:out[ix]=c.rho*y[ix]@ai.T
    return out
def L(d,c,k,s):
    return k+c.solve(s,d.zb)
def aggregate(x,pair,mask,lab):
    z=x[mask]
    denom=logsumexp(z)
    w=np.exp(z-denom)
    row={lab:denom,lab+'_ess':1./(w@w),lab+'_peak':max(w)}
    for galaxy,ref in [('a',pair.da),('b',pair.db)]:
        t=np.bincount(ref['orig'][mask],weights=w)
        row[lab+'_ess_'+galaxy]=1./(t@t);row[lab+'_peak_'+galaxy]=max(t)
    return row
def marginal(tag,rep,nb,na,nA,nB):
    N=8192
    clock=time.perf_counter()
    seeds=zlib.crc32(f'eclipse_marginal_{tag}_{rep}_{nb}_{na}'.encode())
    rng=np.random.default_rng(seeds)
    assert nA>=4 and nB>=1
    randomA=qmc.Sobol(9,seed=seeds).random_base2(13+nA).reshape(1<<nA,N,9)
    randomB=qmc.Sobol(3,seed=seeds+407).random_base2(13+nB).reshape(1<<nB,N,3)
    for y in randomB:rng.shuffle(y)
    arc=empirical('a1','leave',1.)[0]
    d=Pair(rep,N=N,primary=arc,src='vrState')
    sky,k=d.sky(.15)
    a=params(d.a,d.da,sky['ma'],na);b=params(d.b,d.db,sky['mb'],nb)
    c=Coupling(d,.6);err=c.test(d);Z0=np.zeros_like(d.za)
    rho=[0.,.6]
    mA=len(randomA);mB=len(randomB)
    initial=[np.zeros(N),c.solve(d.za,d.zb)]
    f0=c.solve(Z0,d.zb)
    mat=np.empty((mA,N,d.za.shape[1]))
    prob=np.empty((2,mA,N));logs=np.empty((mA,N))
    chk=np.zeros(3)
    for j,u in enumerate(randomA):
        rng.shuffle(u)
        x,w=design(u,np.ones(N))
        chk+=np.array([w.sum(),w@x[:,0],w@x[:,1]])/(N*mA)
        vv=draw(a,x,sky['pi'],'high')
        allow=vv['guard']>=5.
        ax=vector(a,vv)
        za,la=pointing(d.a,d.x+ax,d.da['j'],d.i)
        wt=np.where(allow,np.log(w),-np.inf)
        mat[j]=za
        logs[j]=wt
        prob[0,j]=k+wt+la-d.la
        prob[1,j]=prob[0,j]+c.solve(za,d.zb)
        if j==0:checkA=(za,la,ax)
    n0=np.count_nonzero(np.isfinite(logs))
    assert max(abs(chk-[1.,.5,.5]))<5.e-4,chk
    prior_state=logsumexp(logs,axis=0)-np.log(mA)
    given=logsumexp(prob,axis=1)-np.log(mA)
    even=logsumexp(prob[:,:mA//2],axis=1)-np.log(mA//2)
    maskA=np.isfinite(prior_state)
    # Do not count repeated uses of a single image trajectory as
    # independent data. The particle and image concentration diagnostics
    # answer different questions.
    print('proposals',mA,mB,n0,sum(maskA),chk,time.perf_counter()-clock,flush=True)
    out=[]
    lab=dict(tag=tag,rep=rep,component=nb,primary=na,seed=seeds,N=N,countA=mA,countB=mB,mean=chk[0],
             freq=chk[2],mass1=chk[1],verify=d.err,frac_A=n0/(mA*N))
    for mode in ['circular','apocentre','shifted']:
        for mass in (.01,.05,.25,1.,3.,5.,9.,13.):
            group=[]
            for j,u in enumerate(randomB):
                sb=event(b,u,sky['pi'],np.full(N,mass),mode)
                valid=(sb['guard']>=5.)&maskA
                if j==0:permitted=valid
                else:assert np.all(valid==permitted)
                y=vector(b,sb)
                zb,lb=pointing(d.b,d.y+y,d.db['j'],d.j)
                change=lb-d.lb;fB=c.solve(Z0,zb)-f0
                gB=c.solve(d.za,zb)
                delta=cross(c,zb-d.zb)
                xi=np.einsum('ijk,jk->ij',mat,delta)
                # All the pairings must satisfy the exact correlated
                # pointing identity, including the determinant term.
                for l in (0,mA-1):
                    err=max(err,max(abs(xi[l]+fB+c.solve(mat[l],d.zb)-c.solve(mat[l],zb))))
                err=max(err,max(abs(initial[1]+fB+np.sum(delta*d.za,axis=1)-gB)))
                if j==0 and mass in (1.,13.):
                    qa,la,ax=checkA
                    for i in (0,76):
                        ref=direct(d.a,d.b,d.x[i]+ax[i],d.y[i]+y[i],d.da['j'][i],d.db['j'][i],.6,d.i,d.j)
                        err=max(err,abs(la[i]+lb[i]+c.solve(qa,zb)[i]-ref))
                assert err<1.e-5,err
                base=np.stack([prior_state+k,prior_state+k+initial[1]])
                ob=np.stack([prior_state+k+change,prior_state+k+change+gB])
                both=np.stack([given[0]+change,
                    logsumexp(prob[1]+xi,axis=0)-np.log(mA)+change+fB])
                half=np.stack([even[0]+change,
                    logsumexp(prob[1,:mA//2]+xi[:mA//2],axis=0)-np.log(mA//2)+change+fB])
                group.append(np.stack([ob,both,half]))
            Z=logsumexp(np.stack(group),axis=0)-np.log(mB)
            for q,r in enumerate(rho):
                ok=permitted
                prior=logsumexp(prior_state[ok])
                row=dict(**lab,rho=r,mass=mass,mode=mode,e=MODES[mode],prior=np.exp(prior),used=sum(ok),error=err)
                for label,x in [('null',base[q]),('B',Z[0,q]),('A',given[q]),('both',Z[1,q])]:
                    row.update(aggregate(x,d,ok,label));row[label]-=prior
                row['halfA']=logsumexp(even[q,ok])-prior
                row['halfboth']=logsumexp(Z[2,q,ok])-prior
                row['halfB']=logsumexp(logsumexp(np.stack(group[:mB//2])[:,1,q,ok],axis=0))-np.log(mB//2)-prior
                ix=prob[q,:,ok]
                norm=logsumexp(ix)
                row['orbit_ess']=np.exp(2.*norm-logsumexp(2.*ix))
                row['orbit_peak']=np.exp(np.max(ix)-norm)
                w=np.exp(Z[0,q,ok]-row['B']-prior)
                assert abs(w.sum()-1.)<1.e-7
                for key in ('amp','K','axis','scale'):qstats(row,key,sb[key][ok],w)
                out.append(row)
        print(mode,len(out),err,time.perf_counter()-clock,flush=True)
    root=WIN/tag;root.mkdir(exist_ok=True)
    save(root/f'field_{nb}_{na}_{rep}.csv',out)
def main():
    tag,a,b=sys.argv[1:4]
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),4)
    marginal(tag,rep,*list(product([1,2],repeat=2))[j],int(a),int(b))
if __name__=='__main__':main()
