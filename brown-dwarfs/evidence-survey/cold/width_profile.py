"""Compare scan-dependent image broadening across the 34 B sources.
Use a single width per transit (or per CCD subset). Eliminate amplitude,
sky and a possible slope per CCD and fit the central displacement. These
are shape diagnostics and do not constitute independent astrometry.
"""
from pair_pixels import profiles,WIN,design,Y,L,get,mask
from select_list import save
from types import SimpleNamespace
import numpy as np,sys,os
def unpack(key,name):
    if key.startswith('a'):
        a=get(key);f=name.split('_')
        s=a.flag==0
        if 'first'in f:s&=a.j<=4
        if 'last'in f:s&=a.j>=5
        if 'odd'in f:s&=a.j%2==1
        if 'even'in f:s&=a.j%2==0
        q=mask(a,s);q.t*=Y*(1.-L)
        q.samples=q.y
        center=q.samples.argmax(1)
        q.x=np.arange(q.samples.shape[1])[None,:]-center[:,None]
        q.sig=np.sqrt(np.maximum(1.,q.y)+25.+(.02*q.y)**2)
        q.u=q.U[:,0];q.v=q.U[:,1];q.visit=q.ids
        return q
    with np.load(WIN/'samples.npz')as z:
        a=z[key+'_samples']
        tid,j=z[key+'_index'].T
        pixel,width,u,v,t,row,fov,shear,day=z[key+'_config'].T
    flags=set(name.split('_'))
    pick=np.ones(len(j),bool)
    if 'first'in flags:pick&=j<=4
    if 'last'in flags:pick&=j>=5
    if 'odd'in flags:pick&=j%2==1
    if 'even'in flags:pick&=j%2==0
    visit,i=np.unique(tid[pick],return_inverse=True)
    q=SimpleNamespace(samples=a[pick],j=j[pick],visit=visit,i=i,x=np.arange(12)[None]-pixel[pick,None],
        u=u[pick],v=v[pick],row=row[pick],fov=fov[pick],t=(t[pick]-7.5*Y)*(1.-L),width=width[pick])
    edge=np.median(q.samples[:,[0,1,10,11]],axis=1)
    lum=np.median(q.samples.sum(1)-12.*edge)
    assert lum>100.
    q.sig=np.sqrt(np.maximum(edge,1.)[:,None]+25.+lum*profiles(q.x,.77,7.)[0])
    return q

class Width:
    def __init__(self,key,name):
        self.q=q=unpack(key,name)
        self.key=key;self.name=name
        self.beta=3. if 'low'in name else (12. if 'high'in name else 7.)
        g=np.arange(q.samples.shape[1],dtype=float)
        self.g=np.stack((np.ones_like(g),g-g.mean()),axis=1)[None,:,:1 if 'flat'in name else 2]
        B=self.g/q.sig[:,:,None]
        self.H=np.linalg.qr(B,mode='complete')[0][:,:,B.shape[2]:]/q.sig[:,:,None]
        self.y=self.project(q.samples);self.nw=self.y.shape[1]
        self.M=len(q.i);self.N=len(q.visit)
        self.first=np.r_[0,np.flatnonzero(np.diff(q.i))+1]
        self.ng=np.bincount(q.i);self.weight=np.ones(self.M)
    def project(self,z):
        return np.einsum('ijk,ij->ik',self.H,z)
    def add(self,z):
        return np.add.reduceat(z,self.first,axis=0)
    def evaluate(self,p,w):
        q=self.q
        obj,dc,dw,_=profiles(q.x-p[:,None],w[q.i,None],self.beta)
        A=self.project(obj)
        G=np.stack([self.project(dc),self.project(dw)],axis=2)
        den=np.sum(A*A,axis=1)
        a=np.sum(A*self.y,axis=1)/den
        r=self.y-a[:,None]*A
        da=np.einsum('ijk,ij->ik',G,r-a[:,None]*A)/den[:,None]
        J=-a[:,None,None]*G-A[:,:,None]*da[:,None,:]
        return r,J,a
    def step(self,p,w):
        r,J,m=self.evaluate(p,w)
        s=self.weight
        K=(J.transpose(0,2,1)@J)*s[:,None,None]
        g=np.einsum('ijk,ij->ik',J,r)*s[:,None]
        v=1./np.maximum(K[:,0,0],1.e-9)
        t=K[:,0,1]*v
        v2=1./np.maximum(self.add(K[:,1,1]-t*K[:,0,1]),1.e-9)
        dw=-v2*self.add(g[:,1]-t*g[:,0])
        dp=-g[:,0]*v-t*dw[self.q.i]
        return dp,dw,v2,r,J,m
    def fit(self):
        q=self.q
        w=np.full(self.N,.82);p=np.zeros(self.M)
        for i in range(35):
            dp,dw,v2,r,J,m=self.step(p,w)
            if i in (4,8,13,18) and 'plain'not in self.name:
                self.weight=np.minimum(1.,(self.nw-2)*3./np.maximum(np.sum(r*r,1),1.e-12))
            scale=.65 if i<12 else .48
            p=np.clip(p+np.clip(scale*dp,-.30,.30),-1.25,1.25)
            w=np.clip(w+np.clip(scale*dw,-.145,.145),.48,1.55)
        dp,dw,v2,r,J,m=self.step(p,w)
        chi=self.add((r*r).sum(1)*self.weight)
        err=np.sqrt(v2)
        p0=np.clip(p-.05,-1.25,1.25);h=.00001
        rp=self.evaluate(p0+h,w)[0];rm=self.evaluate(p0-h,w)[0]
        check=np.max(abs((rp-rm)/(2.*h)-self.evaluate(p0,w)[1][:,:,0]))
        assert check<1.e-5
        b=self.first;ans=[]
        for j,i in enumerate(b):
            t=q.i==j
            r0=dict(key=self.key,method=self.name,tid=q.visit[j],t=q.t[t].mean()/Y,u=q.u[t].mean(),v=q.v[t].mean(),
                FOV=q.fov[i],row=q.row[i],n=sum(t),dof=(self.nw-2)*sum(t)-1,chi=chi[j],
                width=w[j],err=err[j],beta=self.beta,step=dw[j],bound=sum(abs(p[t])>1.24),
                step_p=np.max(abs(dp[t])),light=np.median(m[t]),weak=sum(self.weight[t]<.99),
                edge=np.median(q.samples[t][:,[0,1,-1,-2]]),offset=np.median(p[t]),shift=np.std(p[t]),
                check=check)
            ans.append(r0)
        return ans
def run(tag,case,key):
    a=Width(key,case);v=a.fit()
    path=WIN/tag;path.mkdir(exist_ok=True)
    save(path/f'width_{key}_{case}.csv',v)
    w=np.array([s['width']for s in v])
    print(key,case,len(v),np.percentile(w,[0,10,50,90,100]),np.median([s['err']for s in v]),flush=True)
if __name__=='__main__':
    tag,models,keys=sys.argv[1:4]
    cases=models.split(',');idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    i,j=divmod(idx,len(cases))
    run(tag,cases[j],keys.split(',')[i])

