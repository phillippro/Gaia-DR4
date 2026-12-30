"""Direct quadrature of the coherent-motion alternative to a binary.
Use four random coefficients with an isotropic normal prior, uniform log
amplitudes and log periods as in clock_noise.py. Compare scalar likelihood
values and complete integrals with the independent nested calculation.
"""
from clock_noise import *
from cross import CV,parent
def axis(low,high,n):
    u,w=leggauss(n)
    return logrange(.5*(u+1),low,high),np.log(.5*w)
def design(c,P):
    t=TAU*c.t[None,:]/P[:,None]
    u,v=np.cos(c.psi),np.sin(c.psi)
    return c.v@np.stack([u*np.cos(t),u*np.sin(t),v*np.cos(t),v*np.sin(t)],axis=2)
def parts(c,P,J,amp):
    # Jitter and shape are independent. Diagonalize H^T W H, only 4 x 4.
    H=design(c,P)
    V=J[:,None]**2*c.l[None,:]+1.;W=1./V
    R=c.r;A=R.T@(W[:,:,None]*R)
    M=H[:,None].transpose(0,1,3,2)*W[None,:,None,:]
    e,Q=np.linalg.eigh(M@H[:,None]);e=np.maximum(e,0.)
    B=Q.transpose(0,1,3,2)@(M@R)
    s=B[...,0];t=B[...,1];N=np.stack((s*s,s*t,t*t),axis=-1)
    F=1.+(amp[:,None]**2)*e[:,:,None,:]
    h=amp[:,None]**2/F
    ld=np.log(V).sum(1)[None,:,None]+np.log(F).sum(axis=-1)
    a=np.stack((A[:,0,0],A[:,0,1],A[:,1,1]),axis=1)[None,:,None,:]-h@N
    return c.off-.5*(a[...,0]+ld),a[...,1],a[...,2]
def parallax(c,a,b,d):
    g=c.g+b[...,None];h=c.h+d[...,None]
    return a+logsumexp(c.L+.5*(g**2/h-np.log(h)),axis=-1)
def compute(tag,law,dims):
    n,j,k,l=dims
    c=Clock(tag,law,l)
    p,wp=axis(300.,2000.,n);J,wj=axis(.03,14.,j);A,wa=axis(.03,14.,k)
    ll=[];err=0.
    for start in range(0,len(p),8):
        s=slice(start,start+8)
        u=parallax(c,*parts(c,p[s],J,A))
        if start%24==0:
            for x,y in [(0,3),(j//2,k-1),(j-1,k//2)]:
                err=max(err,abs(c(np.array([J[x],A[y],p[start]]))-u[0,x,y]))
        ll.extend(logsumexp(u+wj[None,:,None]+wa[None,None,:],axis=(1,2)))
    ln=logsumexp(np.array(ll)+wp)
    assert err<1.e-6,(tag,law,dims,err)
    w=np.exp(ll+wp-ln)
    return dict(tag=tag,law=law,n=n,j=j,k=k,l=l,logz=ln,err=err,p650=w@((p>650.)&(p<800.)),
                Pmode=p[np.argmax(ll)])
def test(i):
    plan=[(t,law) for t in ['gaia','base']+CV for law in (['coherent'] if t=='gaia' or t.startswith('cv') else ['coherent','common'])]
    t,c=plan[i]
    st=time.time();rs=[]
    for d in [(120,36,36,76),(208,60,60,128),(336,88,88,160)]:
        y=compute(t,c,d);y['dt']=time.time()-st
        y['delta']=y['logz']-rs[-1]['logz'] if rs else ''
        rs.append(y)
        print(y,flush=True)
        if len(rs)>1 and abs(y['delta'])<.0005:break
    assert abs(rs[-1]['delta'])<.005
    save(P/('cgrid_'+t+'_'+c+'.csv'),rs)
if __name__=='__main__':test(int(os.environ.get('SLURM_ARRAY_TASK_ID','0')))

