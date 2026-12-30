"""How vulnerable is the 600-day conditional circular result to either
shape? Profile physical 3D stellar orbits and elliptical motion on B.
Vary both eccentricities and mean anomalies, in a stated finite set.
"""
import os,sys,math,time
import numpy as np
import host_linear as l
import circle_host as c
from host_snapshot import read,cover
from orbit_search import search
from continuous_host import shifted,design,AU
def wave(t,period,e,phase):
    f=np.atleast_1d(1./np.asarray(period))
    mean=(t[None,:]*f[:,None]+phase+.5)%1.-.5
    mean*=2.*np.pi
    E=mean+.85*e*np.sign(np.sin(mean))
    for j in range(16):
        v=(E-e*np.sin(E)-mean)/(1.-e*np.cos(E));E-=v
        if np.max(abs(v))<2.e-13:break
    assert np.max(abs(E-e*np.sin(E)-mean))<1.e-10
    w=np.sqrt(1.-e*e)
    return np.stack([np.cos(E)-e,w*np.sin(E)],axis=-1),np.stack(
        [-np.sin(E),w*np.cos(E)],axis=-1)/(1.-e*np.cos(E))[...,None]
def operator(d,pa,e,phase,primary):
    ma,mb,_,plx=d.meta[4:8]
    pa=np.atleast_1d(pa)
    i=len(d.ti);j=i*2;k=j+len(d.tg)
    y=np.zeros((len(pa),len(d.r),6 if primary else 4))
    t=np.r_[d.ti,d.tg,d.tr] if primary else d.ti
    sky,speed=wave(t-d.ref,pa,e,phase)
    y[:,:j:2,:2]=sky[:,:i];y[:,1:j:2,2:4]=sky[:,:i]
    if not primary:
        y[:,:j]*=np.repeat(d.bb,2)[None,:,None]
        return y*l.scale(mb,plx,pa)[:,None,None]
    y[:,j:k,:2]=-d.s[None,:,None]*sky[:,i:i+len(d.tg)]
    y[:,j:k,2:4]=-d.c[None,:,None]*sky[:,i:i+len(d.tg)]
    y[:,k:-1,4:]=-speed[:,-len(d.tr):]*((2.*np.pi*AU)/(86400.*plx*pa))[:,None,None]
    return y*(13.*l.scale(ma*l.J,plx,pa))[:,None,None]
def verify(d):
    f,star=design(d)
    ps=np.array([10.1,60.,100.,130.,365.,600.,979.2])
    z=operator(d,ps,0.,0.,True)
    assert np.max(abs(star(ps)-z))<1.e-6
    for e in (.2,.4,.8):
        u=np.array([-320.432,11.7,230.72])
        t=ps*1.e-6
        for p,q in zip(ps,t):
            num=(wave(u+q,p,e,.375)[0]-wave(u-q,p,e,.375)[0])/(2*q)
            vel=wave(u,p,e,.375)[1]*2*np.pi/p
            np.testing.assert_allclose(num,vel,rtol=5.e-6,atol=1.e-8)
def run(job,pilot=False,nested=False):
    d=read(7)
    start=time.perf_counter()
    verify(d)
    V,r,info=l.whiten(d.H,d.C,d.r,d.keep)
    a,e0,a_c,e_c,ma,mb,mc,plx=d.meta[:8]
    limit=.4*a*(1.-e0)*(mb/(3.*(ma*l.J+mc)))**(1./3.)
    first=[(.4,i/8.)for i in range(8)]+[(.8,i/8.)for i in range(8)]
    second=[(.2,i/8.)for i in range(8)]+first
    circ=(0.,0.)
    if job<16:
        eA,pa=first[job]
        group=[(p,*circ)for p in (100.,500.,600.)]+[(600.,*x)for x in second]
        t=np.r_[d.ti,d.tg,d.tr]
        count=math.ceil(.099*np.ptp(t)*3)*4
        grid=1./np.linspace(.001,.1,count+1)
        def star(p):return operator(d,p,eA,pa,True)
        mode='finite'
    else:
        eA,pa=circ
        group=[(p,*second[job-16])for p in (100.,500.,600.)]
        blocks=cover(d,.2)
        grid=1./np.concatenate([z['start']+(np.arange(z['count'])+.5)*z['width']for z in blocks])
        star=design(d)[1]
        mode='continuous'
    # Use a common threshold. The frequency allowance only extends the
    # circular stellar case to continuous periods. It is excess tolerance for
    # the finite alternatives with an eccentric planet.
    c.CUT=shifted(.2)
    if pilot:grid=grid[::9];group=group[:1]+group[-1:]
    grid=np.unique(np.r_[grid,l.P])
    if nested:
        assert job<16
        grid=grid[(ma*(grid/l.Y)**2)**(1./3.)*(1.+eA)<=.30*a_c*(1.-e_c)]
    out=[]
    for idx,(p,eB,pb)in enumerate(group):
        X=operator(d,p,eB,pb,False)[0]
        B=V@X
        aa,bb,lo,hi,op,hp,free,free_low,fp,calls,qa,baseline,ex=search(
             B,r,V,star,grid,32,True,7,'206893',p,job)
        Z=V@star(op)[0]
        A=aa.reshape(3,2)
        size=np.sqrt(aa@aa/2.)
        assert size<=1.+1.e-8 and np.linalg.norm(A.T@A-np.eye(2)*size**2)<1.e-8
        U=np.linalg.qr(Z,mode='reduced')[0];U2=np.linalg.qr(B-U@(U.T@B),mode='reduced')[0]
        z=r-B@bb-Z@aa
        v=np.linalg.norm(U2.T@z)**2+c.ETA*np.linalg.norm(U.T@z)**2
        assert abs(v-c.CUT)<5.e-6,(v,c.CUT)
        apo=(mb/l.J*(p/l.Y)**2)**(1./3.)*(1.+eB)
        a_apo=(ma*(op/l.Y)**2)**(1./3.)*(1.+eA)
        cap_A=.30*a_c*(1.-e_c)
        data=dict(job=job,i=idx,period=p,eA=eA,phaseA=pa,eB=eB,phaseB=pb,grid=len(grid),
                  model=mode,n=32,cut=c.CUT,stat=v,achieved=lo,ceiling=min(hi,free),upper_raw=hi,
                  control=baseline['upper_mj'],free=free,period_lower=op,period_upper=hp,mass_a=13.*size,
                  b_apo=apo,b_limit=limit,pass_b=int(apo<=limit),a_apo=a_apo,a_limit=cap_A,
                  pass_a=int(a_apo<=cap_A),**{'a%d'%i:v for i,v in enumerate(aa)},
                  **{'b%d'%i:v for i,v in enumerate(bb)})
        assert lo<=data['ceiling']+1.e-6
        out.append(data)
        print(job,idx,p,eA,pa,eB,pb,lo,data['ceiling'],qa,time.perf_counter()-start,flush=True)
    if nested:assert all(x['pass_a']==1 for x in out)
    l.emit(('shape_probe_'if pilot else ('hierarchy_' if nested else 'shape_'))+str(job),out)
if __name__=='__main__':run(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1]=='check',sys.argv[1]=='nested')
