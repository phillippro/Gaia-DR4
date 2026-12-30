"""Can unmodelled stellar acceleration concentrate power near a short period?
Use actual visits, independent sky coordinates on A, no B measurements.
A component of every nuisance model is the RV-identified binary waveform
with arbitrary Thiele-Innes amplitudes. Search a second circular orbit.
"""
from field_stress import *
from scipy.stats import ncx2
def pick(k,mask):
    g=[x for x in rd(P/'input'/f'{k}.csv')if x['mode']==mask and x['body']=='A']
    r=next(x for x in rd(N/f'field_{k}.csv')if x['target']=='1'and x['clock']=='main')
    clocks={v['clock']:v for v in rd(N/'clocks.csv')if v['field']==k}
    t,u,v,y,d,s,A,B=data_for(g,r)
    if k=='w13':q=clocks['secondary']
    if k=='w25':q=clocks['main']
    if k=='w14':q=clocks['transit']
    if k!='w25':A=np.c_[A,roll(t,clocks['main'],d,u,v)]
    return q,t,u,v,y,d,s,A,B
def orth(X,H):
    X=X-H@(H.T@X)
    Q,R=np.linalg.qr(X)
    assert np.min(abs(R.diagonal()))>1.e-9
    return Q
def curve(Q,y):
    return np.sum((Q@y)**2,axis=1)
def run(k,mask,floor,rep,count,folder,density):
    q,t,u,v,y,d,s,A,B=pick(k,mask);sig=np.hypot(s,floor)
    p0=float(q['P']);fmin,fmax=1./300.,1./10.
    if k=='w14':fmin,fmax=1./40.,1./.50
    J=int(np.ceil((fmax-fmin)*np.ptp(t)*density))+1
    f=np.sort(np.unique(np.r_[1./p0,np.linspace(fmin,fmax,J)]));p=1./f
    ix=np.searchsorted(f,1./p0)
    M=len(p)
    A=A/sig[:,None];y=y/sig
    Q=np.linalg.qr(A)[0]
    U=orth(B/sig[:,None],Q)
    full=np.c_[Q,U]
    res=y-Q@(Q.T@y)
    generated=U@(U.T@res);g2=generated@generated
    residual=res-generated
    V=np.array([roll(t,dict(P=b,e=0.,T=q['T']),d,u,v)/sig[:,None]for b in p])
    seed=vf.nums('curvature_v2'+str(rep)+k+mask+str(floor)+str(density))
    rg=np.random.default_rng(seed)
    z=rg.normal(size=(len(y),count))
    out=[];points=[]
    for label,H,base in [('tied',Q,res),('free',full,residual)]:
        M1=V-H@(H.T@V)
        Z,R=np.linalg.qr(M1);Z=np.swapaxes(Z,1,2)
        assert np.min(abs(np.diagonal(R,axis1=1,axis2=2)))>.001
        val=curve(Z,y)
        mean=curve(Z,generated)
        leak=np.linalg.svd(Z[ix]@U,compute_uv=False)
        true=val[ix]
        i=val.argmax()
        best=val[i]
        assert np.max(abs(val-curve(Z,base)))<1.e-6
        null=np.zeros(count);from_acc=np.zeros(count)
        at=(Z[ix]@z);fixed0=(at**2).sum(0)
        fixed1=((at+(Z[ix]@generated)[:,None])**2).sum(0)
        for j in range(0,len(val),256):
            block=Z[j:j+256].reshape(-1,len(y))
            y0=block@z
            a=(y0.reshape(-1,4,count)**2).sum(1)
            b=((y0+(block@generated)[:,None]).reshape(-1,4,count)**2).sum(1)
            null=np.maximum(null,a.max(0));from_acc=np.maximum(from_acc,b.max(0))
        assert np.min(null-fixed0)>-1.e-6 and np.min(from_acc-fixed1)>-1.e-6
        if label=='free':assert abs(null-from_acc).max()<1.e-6
        out.append(dict(key=k,mask=mask,floor=floor,base=label,n=len(y),rank=H.shape[1],bank=len(p),density=density,P=p0,
             seed=seed,rep=rep,draws=count,baseline=base@base,acc_chi=g2,delta=true,final=base@base-true,period=p[i],peak=best,above=(val>=true).sum(),
             lambda_acc=mean[ix],frac=mean[ix]/g2,strongest=p[mean.argmax()] if label=='tied'else '',peak_lambda=mean.max(),
             max_cos=leak.max(),min_cos=leak.min(),p_given=chi2.sf(true,4),p_acc=ncx2.sf(true,4,mean[ix]),
             fixed0=(fixed0>=true).sum(),fixed1=(fixed1>=true).sum(),blind0=(null>=best).sum(),blind1=(from_acc>=best).sum(),
             given0=(null>=true).sum(),given1=(from_acc>=true).sum(),q99=np.quantile(null,.99),q99_acc=np.quantile(from_acc,.99)))
        if rep==0:
            for a,l,w in zip(p,val,mean):
                points.append(dict(key=k,mask=mask,floor=floor,base=label,p=a,power=l,from_acc=w))
    dest=N/folder;dest.mkdir(exist_ok=True)
    fn=f'{k}_{mask}_{int(round(1000.*floor)):03d}_{density}'
    save(dest/(f'null_{fn}_{rep}.csv'),out)
    if rep==0:save(dest/('peak_'+fn+'.csv'),points)
    print([(r['key'],r['base'],r['delta'],r['lambda_acc'],r['period'],r['peak'],r['p_acc'],r['blind0'])for r in out],flush=True)
if __name__=='__main__':
    s=sys.argv[1].split(',');i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));rep,idx=divmod(i,len(s))
    k,m,f0=s[idx].split('/')
    run(k,m,float(f0),rep,int(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
