"""Hierarchical outer-orbit priors for HD 8291.

Draw the perturbing mass first. Conditional on the known binary, draw
eccentricity uniformly over the admissible range and period log-uniformly
between its allowed limits. This differs from rejecting unsafe prior draws.
The same transformation defines the opposite ellipse on B for the control.
"""
from long13 import *
class Spaced(Long):
    def __init__(self,*args):
        super().__init__(*args)
        assert self.key=='w07'and self.host in ('A','BC')
        self.safety=float(self.name.split('-g')[-1])
        assert self.safety in (3.,5.) and self.p1>=180000.
    def sample(self,n):
        rg=self.rg
        a=rg.random((n,17))
        if self.frame=='orbitacc':
            return super().sample(n)
        label='w07_base_orbitacc_'+self.frame+'_'+str(self.rep)+'.npz'
        with np.load(vf.STORE/'change7'/label)as f:
            ids=rg.choice(len(f['a']),n,replace=False)
            a[:,:9]=f['a'][ids]
            self.unique=len(set(ids));self.ess=self.unique
            self.gap=max(abs(solve(self.h,self.params(a)[1],1)[:,0]-f['keep'][ids,0]))
            assert self.gap<2.e-5
        for j in [13,15,16]:a[:,j]=T*(a[:,j]-.5)
        self.admit=self.extra(a)[4].mean()
        return a
    def extra(self,a):
        x,z=self.params(a)
        ms=starmass(self.key,a[:,9])
        m=vf.mphys(x[:,0],x[:,1],x[:,4],ms,np.sqrt(1.-a[:,5]**2))[0]
        mass=self.mm[0]*(self.mm[1]/self.mm[0])**a[:,11]
        M=ms+m/J
        a0=np.cbrt(M*(x[:,0]/Y)**2)
        inner_apo=a0*(1.+x[:,1])
        minperi=self.safety*inner_apo
        M=M+mass/J
        cap=np.cbrt(M*(self.p1/Y)**2)
        ehi=np.minimum(self.emax,1.-minperi/cap)
        e=ehi*a[:,12]
        pmin=np.maximum(self.p0,Y*np.sqrt((minperi/(1.-e))**3/M))
        assert np.all((ehi>0.)&(pmin<self.p1))
        p=pmin*(self.p1/pmin)**a[:,10]
        axis=np.cbrt(M*(p/Y)**2);alpha=mass/(M*J)*axis
        X=np.c_[p/(1.-vf.LB),e,a[:,13]/T,alpha,2.*a[:,14]-1.,a[:,15],a[:,16]]
        z[:,16:]=X;z[:,9:16]=X;z[:,14]+=np.pi
        v=velocities(X)
        guard=axis*(1.-e)/inner_apo
        assert guard.min()>=self.safety-1.e-10
        return x,z,v,mass,guard>5.,m,ms
def run(tag,config,rep,power,ngen):
    frame,dest,law=config.split('/')
    seed=vf.nums(f'spaced07{tag}_{config}_{rep}_{power}_{ngen}');rg=np.random.default_rng(seed)
    k='w07';case='base'
    t=Spaced(k,case,frame,dest,law,rg,rep)
    a,Z,log=temper(t,1<<power,ngen)
    lab='w07_base_'+config.replace('/','_')+'_'+str(rep)
    r=dict(key=k,rv=case,frame=frame,dest=dest,law=law,rep=rep,seed=seed,N=len(a),sweeps=ngen,steps=len(log),
          min_acc=min(r['acceptance']for r in log),mean_acc=np.mean([r['acceptance']for r in log]),parents=log[-1]['unique'],
          sec=log[-1]['seconds'],spacing=t.safety)
    path=vf.OUT/tag;path.mkdir(exist_ok=True,parents=True)
    store=vf.STORE/tag;store.mkdir(exist_ok=True,parents=True)
    vf.save(path/('stages_'+lab+'.csv'),log)
    result=t.result(a,Z,r,path,lab)
    np.savez_compressed(store/(lab+'.npz'),a=a,**result)
if __name__=='__main__':
    tag,cfg,power,ngen=sys.argv[1:5];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0));a=cfg.split(',');rep,j=divmod(i,len(a))
    run(tag,a[j],rep,int(power),int(ngen))
