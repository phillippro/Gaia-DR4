"""Check sensitivity to off-axis *light* in the Gaia pixels of W27.

At fixed centring, shape and weights the injection and the projection
onto the nuisance complement commute. Change those assumptions in
separate runs. The resampling unit is a group of visits separated from
the next by at least a day. No new companion Poisson noise, field-angle
dependent chromatic response or orbital motion included.
"""
from window_shape import *
def target_list():
    pos=vf.rd(WIN/'traceFull'/'position_free_80.csv')+vf.rd(WIN/'traceFull'/'position_free_tilt_80.csv')
    ans=[]
    for i,v in enumerate(pos):
        f,a,b=(float(v['constant']),0.,0.)if v['tag']=='constant'else tuple(float(v[k])for k in ['fitF','fit_cos','fit_sin'])
        ans.append((v['case']+'_'+v['tag'],float(v['mode_sep']),float(v['mode_PA']),f,a,b))
    for d in [125.,210.,315.]:
        for f in [.01,.02,.03,.05]:
            for i in range(20):
                a=(i+.319)*18.
                ans.append(('ring',d,a,f,0.,0.))
    return ans
def signal(obj,ids,sep,pa,f,a,b,how):
    q=obj.q
    angle=np.deg2rad(pa)
    xy=np.c_[np.sin(angle),np.cos(angle)]*sep[:,None]
    d=(xy[:,0,None]*q.u+xy[:,1,None]*q.v)/q.width
    L=q.x[None,:,:]
    B=f[:,None]+a[:,None]*np.cos(T*q.t/PSTAR)+b[:,None]*np.sin(T*q.t/PSTAR)
    assert np.min(B)>=-1.e-7
    shift=(B/(1.+B))*d if how=='pull'else d*0.
    width=obj.w*({'red':1.12,'blue':.90}.get(how,1.))
    # Pixel residuals in the centroid reference frame. Add a blend,
    # allow its presence to change the recorded centre in the pull test,
    # and fit the complete local and global nuisance space again.
    add=shape(L-(d-shift)[:,:,None],width,obj.b)[0]*B[:,:,None]
    core=shape(L+shift[:,:,None],obj.w,obj.b)[0]-shape(L,obj.w,obj.b)[0]
    z=obj.remove(np.einsum('qnk,nkr->qnr',add+core,obj.Z).reshape((len(B),-1)))
    return z,xy
def wildscore(obj,V):
    y=obj.y
    groups=obj.q.t[np.r_[0,np.flatnonzero(np.diff(obj.q.i))+1]]
    ix=np.r_[0,np.flatnonzero(np.diff(groups)>=1.)+1]
    blocks=np.add.reduceat(obj.aggregate(V*y),ix,axis=1)
    z=V@y
    assert max(abs(z-blocks.sum(1)))<1.e-6
    return z,blocks
def conduct(tag,model,how,pw,mi):
    obj=Differential('w27',model)
    q=obj.q
    seed=vf.nums(f'inject_W27_{tag}_{model}_{how}_{pw}')
    rng=np.random.default_rng(seed)
    d,t,xy=grid(54,96);n=len(xy)
    M=1<<pw;N=1<<mi
    T0=monotonic()
    V=np.empty((n,len(obj.y)))
    for i in range(0,n,48):V[i:i+48]=obj.template(xy[i:i+48])
    G=np.linalg.norm(V,axis=1)
    V/=G[:,None]
    z,w=wildscore(obj,V)
    blocks=w.shape[1]
    def simulate(m):
        sign=2.*rng.integers(0,2,(blocks,m))-1.
        return w@sign
    L=[]
    for j in range(0,M,512):L.append(np.max(simulate(min(M-j,512)),axis=0))
    null=np.concatenate(L)
    threshold=np.quantile(null,[.95,.99,.999])
    hit=(np.sum(null>=max(z))+1)/(1.+M)
    peak=np.argmax(z)
    pool=target_list()
    rows=[]
    print(model,how,blocks,threshold,max(z),hit,monotonic()-T0,flush=True)
    for i in range(0,len(pool),25):
        ls=pool[i:i+25]
        arg=[np.array(x)for x in zip(*ls)]
        S,P=signal(obj,*arg,how)
        score=V@S.T
        if how=='nominal':
            j=4 if not i else 0
            step=obj.template(P[j:j+1])[0]*ls[j][3]
            assert max(abs(S[j]-step))<1.e-7
        # At the dynamically selected sky points, report the physical
        # response and the data on precisely the same angular grid.
        exact=obj.template(P)
        for j,(label,r,a,f,c,s) in enumerate(ls):
            cur=score[:,j]
            pure=exact[j]
            norm=pure@pure
            measured=(pure@obj.y)/norm
            pred=(pure@S[j])/norm
            sd=np.linalg.norm(obj.aggregate(pure*(obj.y-measured*pure)))/norm
            reps=N if label=='ring'else M
            qmax=qpos=inc=poslim=count0=0
            diff=np.linalg.norm(xy-P[j],axis=1)
            obs=z+cur
            sub=[]
            for start in range(0,reps,512):
                m=min(512,reps-start)
                sim=simulate(m)+cur[:,None]
                idx=np.argmax(sim,axis=0)
                mx=sim[idx,np.arange(m)]
                ok=mx>threshold[1];good=diff[idx]<=58.95
                qmax+=ok.sum();qpos+=(ok&good).sum();inc+=good.sum()
                count0+=np.sum(mx<=max(z))
                poslim+=np.sum(mx>threshold[0])
                sub.extend(diff[idx])
            ans=dict(model=model,how=how,source=label,sep=r,angle=a,f=f,ca=c,sa=s,seed=seed,
                       n=len(obj.start),nccd=len(q.i),blocks=blocks,null=M,grid=n,sims=reps,
                       peak_E=xy[peak,0],peak_N=xy[peak,1],height=z[peak],p=hit,
                       f95=threshold[0],f99=threshold[1],f999=threshold[2],measured=measured,
                       sigma=sd,formal=norm**(-.5),recovered=pred,expected=max(cur),lost=count0,
                       crossed=qmax,detected=qpos,located=inc,loose=poslim,med_error=np.median(sub),
                       actual=max(obs),found=diff[np.argmax(obs)],add_detect=int(max(obs)>threshold[1]and diff[np.argmax(obs)]<=58.95))
            rows.append(ans)
        if i==0:print([round(v['detected']/v['sims'],3)for v in rows[:4]],monotonic()-T0,flush=True)
    dest=WIN/tag;dest.mkdir(exist_ok=True)
    vf.save(dest/f'light_{model}_{how}.csv',rows)
    print(len(rows),monotonic()-T0,flush=True)
if __name__=='__main__':
    tag,cases,pw,mi=sys.argv[1:5];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    model,how=cases.split(',')[i].split(':')
    conduct(tag,model,how,int(pw),int(mi))
