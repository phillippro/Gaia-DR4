"""Measured B constraints allowing an unknown coherent circular stellar planet.
Retain both outer bounds and explicit feasible orbit pairs, for every task.
"""
import os,sys,csv,time,math
import numpy as np
import host_linear as l
import circle_host as c
pilot=sys.argv[1]=='check'
fine=sys.argv[1]=='refine'
job=int(os.environ['SLURM_ARRAY_TASK_ID'])
cases=[(7,p)for p in l.P]+[(15,p)for p in [100.,171.4,365.25,500.,600.,800.,1000.]]
cases+=[(3,p)for p in [100.,500.,800.,1000.]]+[(11,p) for p in [45.90673575129534,100.,289.1644908616188,500.]]
task,p=cases[job]
sys.argv=[sys.argv[0],str(task)]
import identifiable as old
from forward import additional
limit=13.
def main():
    started=time.perf_counter()
    m,x,h,H,C,keep,version,chi=old.model()
    assert not h
    obs,meta,_=m.predict(x,h)
    ma,mb,_,plx=meta[4:8]
    y=np.r_[m.y-obs,m.d['ma']-x[12 if m.known else 6]]
    V,r,info=l.whiten(H,C,y,keep)
    d=m.d
    t=np.r_[d['ti'],d['tg'],d['tr']]
    def star(pa):
        pa=np.atleast_1d(pa)
        alpha=l.scale(ma*l.J,plx,pa)*limit
        amp=alpha*2.*np.pi*149597870700./(86400.*plx*pa)
        q=old.rawstar(m,1./pa)
        q[:,:,:4]*=alpha[:,None,None]
        q[:,:,4:]=q[:,:,[5,4]]*np.array([-1.,1.])[None,None,:]*amp[:,None,None]
        return q
    # Reconstruct a full unit circular orbit including the velocity phase,
    # independently for an arbitrary inclination, node and reference phase.
    ps=np.array([14.,100.,197.29,360.04,981.31])
    inc=1.09;phase=.371;node=2.91
    element=np.c_[np.log(ps),np.full(len(ps),np.log(limit)),np.zeros(len(ps)),
                  np.tile(np.array([np.cos(inc),node,0.,phase]),(len(ps),1))]
    z=additional(t-m.ref,element,ma,plx,True)
    vec=np.array([[np.sin(node),np.cos(node)*np.cos(inc)],[np.cos(node),-np.sin(node)*np.cos(inc)],
                  [0.,np.sin(inc)]])@np.array([[np.cos(phase),-np.sin(phase)],[np.sin(phase),np.cos(phase)]])
    u=np.zeros((len(ps),m.N+1))
    u[:,m.icol]=z[:,:m.ni,:2].reshape(len(ps),-1)
    u[:,m.acol]=-np.einsum('ijk,jk->ij',z[:,m.ni:-m.nr,:2],d['H'][:,:2])
    u[:,-1-m.nr:-1]=-z[:,-m.nr:,2]
    error=np.max(abs(star(ps)@vec.ravel()-u));assert error<1.e-6,error
    k=l.scale(mb,plx,p)
    b=old.rawstar(m,np.array([1./p]))[0,:,:4].copy()
    b[:2*m.ni]*=np.repeat(d['bb'],2)[:,None]
    b[2*m.ni:]=0.
    B=V@b*k
    nu=36 if fine else 12
    count=math.ceil(.099*np.ptp(t)*3)*(nu//3)
    freq=np.linspace(.001,.1,count+1)
    if pilot:freq=freq[::17]
    grid=np.unique(np.r_[1./freq,p,l.P])
    from orbit_search import search
    n=52 if fine else 32
    aa,bb,best,maxupper,op,high_period,free,freelow,free_period,calls,qa,baseline,examples=search(
        B,r,V,star,grid,n,False,task,m.k,p,job)
    # Independent vector check of the retained pair and exact recovery
    # of a physical Keplerian sky orbit and velocity at the witness.
    Z=V@star(op)[0]
    U=np.linalg.qr(Z,mode='reduced')[0]
    T=np.linalg.qr(B-U@(U.T@B),mode='reduced')[0]
    noise=r-B@bb-Z@aa
    v=np.linalg.norm(T.T@noise)**2+c.ETA*np.linalg.norm(U.T@noise)**2
    assert abs(v-c.CUT)<2.e-6
    a=aa.reshape(3,2);size=np.sqrt(aa@aa/2)
    assert size<=1.+1.e-7
    test_error=0.
    if size>1.e-10:
        n1,n2=a.T/size
        normal=np.cross(n1,n2)
        # For the east,north,depth convention, normal_z = -cos(i).
        cos=-normal[2]
        # first node vector is [sin(O),cos(O),0], so n1 cross n2
        # projects to [cos(O),-sin(O)]*sin(i).
        omega=np.arctan2(-normal[1],normal[0])
        u0=np.array([np.sin(omega),np.cos(omega),0.])
        phase=np.arctan2(-u0@n2,u0@n1)
        orbit=np.array([[np.log(op),np.log(size*limit),0.,np.clip(cos,-1.,1.),omega,0.,phase]])
        z=additional(t-m.ref,orbit,ma,plx,True)[0]
        calc=np.r_[z[:m.ni,:2].ravel(),-np.einsum('jk,jk->j',z[m.ni:-m.nr,:2],d['H'][:,:2]),-z[-m.nr:,2],0.]
        test_error=np.max(abs(calc-star(op)[0]@aa))
        assert test_error<1.e-5,test_error
    result=dict(job=job,task=task,hd=m.k,case=version,period=p,mb=mb,ma=ma,plx=plx,k=k,oversample=nu,
                weight=c.ETA,cut=c.CUT,grid=len(grid),n=n,processed=qa,calls=calls,
                control=baseline['upper_mj'],free_hi=free,free_lo=freelow,free_period=free_period,
                achieved=best,ceiling=maxupper,bracket=maxupper/best-1.,period_lower=op,period_upper=high_period,
                mass_a=limit*size,stat=v,proof=error,orbit_error=test_error,**{'a%d'%i:v for i,v in enumerate(aa)},
                **{'b%d'%i:v for i,v in enumerate(bb)})
    print(job,m.k,p,'bounds',best,maxupper,'free',free,'n',qa,'seconds',time.perf_counter()-started,flush=True)
    prefix='joint_probe_'if pilot else ('joint_refine_' if fine else 'joint_')
    l.emit(prefix+str(job)+'_limit',[result])
    l.emit(prefix+str(job)+'_top',sorted(examples,key=lambda r:-r['upper'])[:18])
if __name__=='__main__':main()
