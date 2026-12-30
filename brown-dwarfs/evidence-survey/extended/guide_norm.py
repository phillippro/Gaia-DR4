"""Numerically integrate the normalized velocity proposal against known
moments of the isotropic, log-uniform prior. Independent of any velocities.
"""
from guided import *
def test_norm(c,style,e):
    h=Anchored(c,1)
    # Three fixed information matrices. Exercise both pole-dominated
    # proposals and diffuse, nearly zero velocity amplitudes.
    outs=[]
    for test,K in enumerate([(0.,0.),(3.,-6.),(-14.,9.)]):
        a=1./[.95,2.4,5.8][test]**2;b=(-.3+.3*test)*a;f=a*2.
        d=K[0]*a+K[1]*b;g=K[0]*b+K[1]*f
        key=sr.seed(c,style,test,3674787)
        ma=J*(.4 if h.close else h.meta[2]);mb=90. if h.close else J*h.meta[3]
        n=1<<e
        u=qmc.Sobol(15,scramble=True,seed=key).random_base2(e)
        vals={s:[] for s in laws(h)}
        for start in range(0,n,8192):
            z=u[start:start+8192];r=len(z)
            meta=np.zeros((r,37));meta[:,36]=91.46
            M=np.array([a,b,f,d,g])[:,None]+np.zeros(r)
            orbit=np.c_[10.*30.**z[:,0],.8*z[:,1],z[:,2]]
            y,q=velocity(h,meta,orbit,M,z,style)
            lnq=np.log(y[:,3]/(y[:,0]/Y)**(2/3)/(ma/J)**(1./3.)/(meta[:,36] if h.close else 1.))
            for law in vals:
                l,r0,j=ranges(np.array([ma]),np.array([mb]),law)
                L=np.log(l[0]);H=np.log(r0[0]);x=(lnq-L)/(H-L)
                p=np.where((x>0.)&(x<1.),np.exp(-q)/(H-L),0.)
                r1=np.c_[p,p*x,p*y[:,4],p*y[:,4]**2,p*np.sin(y[:,6]),p*np.cos(y[:,6])]
                vals[law].append(r1)
        ref=np.array([1.,.5,0.,1./3.,0.,0.])
        for k,blocks in vals.items():
            x=np.vstack(blocks);est=x.mean(0);sd=x.std(0)/np.sqrt(n)
            chi=np.max(abs(est-ref)/sd)
            assert chi<7. and max(abs(est-ref))<.09,(c,test,k,est,sd)
            outs.append(dict(case=c,style=style,state=test,law=k,seed=key,n=n,integral=est[0],std=sd[0],
                u=est[1],cosi=est[2],cos2=est[3],sino=est[4],coso=est[5],worst=max(abs(est-ref)),scaled=chi))
    return outs
if __name__=='__main__':
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    v=test_norm(['g239-hip-ground-faint','hd107692-hip-ground'][idx//2],idx%2,int(sys.argv[1]))
    write(HERE/('guide_norm_'+str(idx)+'.csv'),v)
    print(len(v),max(x['worst'] for x in v))
