"""Check the frequency grid, calibration and departures from circular geometry.
Per-array work lists use separate jobs for geometry and calibration stresses.
Any elliptic displacement has fixed eccentricity and anomaly in a given row.
"""
import os,sys,math,time
import numpy as np
from scipy.optimize import least_squares
import host_linear as l
pilot=sys.argv[1]=='check'
index=int(os.environ['SLURM_ARRAY_TASK_ID'])
base=[(7,'bracket',t,0.,0.,0.,0.)for t in (12,36)]+[(15,'original',12,0.,0.,0.,0.),(3,'PZTel',12,0.,0.,0.,0.)]
base.extend((7,tag,12,0.,0.,0.,0.)for tag in ('omit','global','shift_only','n90','double','night','noGaia','noHip'))
base.extend((7,'eccA',6,e,a,0.,0.)for e in (.4,.8)for a in np.arange(8)/8.)
base.extend((7,'eccB',6,0.,0.,e,a)for e in (.4,.8)for a in np.arange(8)/8.)
task,case,oversample,eA,phaseA,eB,phaseB=base[index]
sys.argv=[sys.argv[0],str(task)]
import identifiable as old
focus=[100.,130.,171.4,277.59,365.25,500.,600.,800.,1000.]
def basis(t,p,e,angle):
    m=2*np.pi*((t[None,:]/np.atleast_1d(p)[:,None]+angle+.5)%1.-.5)
    E=m+.85*e*np.sign(np.sin(m)) if e else m.copy()
    if e:
        for i in range(15):
            de=(E-e*np.sin(E)-m)/(1.-e*np.cos(E));E-=de
            if abs(de).max()<1.e-13:break
    assert np.max(abs(E-e*np.sin(E)-m))<1.e-11
    return np.stack([np.cos(E)-e,np.sqrt(1.-e*e)*np.sin(E)],-1),np.stack(
           [-np.sin(E),np.sqrt(1.-e*e)*np.cos(E)],-1)/(1.-e*np.cos(E))[...,None]
def matrices(m,p,is_star):
    p=np.atleast_1d(p);d=m.d
    out=np.zeros((len(p),m.N+1,6 if is_star else 4))
    e,a=(eA,phaseA)if is_star else(eB,phaseB)
    ti,tg,tr=d['ti'],d['tg'],d['tr']
    sky,rv=basis(np.r_[ti,tg,tr]-m.ref,p,e,a)
    out[:,m.icol]=old.images(sky[:,:m.ni],out.shape[-1])
    if is_star:
        temp=sky[:,m.ni:m.ni+len(tg)]
        out[:,m.acol,:2]=-temp*d['s'][None,:,None]
        out[:,m.acol,2:4]=-temp*d['c'][None,:,None]
        out[:,2*m.ni+len(tg):-1,4:]=-rv[:,-len(tr):,:]
    else:
        out[:,m.icol]*=np.repeat(d['bb'],2)[None,:,None]
    return out
def solve():
    started=time.perf_counter()
    m,x0,h,H,C,keep,label,chi=old.model()
    d=m.d;j=2*m.ni
    assert not h
    u=12 if m.known else 6
    if case in ('global','shift_only'):
        from replaced import replace
        z=replace(label='global' if case=='global' else 'precise')
        C[:j,:j]+=z['ci']-d['ci']
        m.y[:j]=np.nan_to_num(z['xy'])
    elif case=='omit':
        bad=(d['ti'].astype(int)==60127)&d['bb']&(d['cams']=='GRAVITY')
        assert bad.sum()==1
        keep[:j]&=~np.repeat(bad,2)
    elif case=='n90':
        from replaced import directory
        X,M,w,*_=old.load(m.k,0,[directory(m.k,'bracket',0)],minruns=2)
        s=np.array([old.quant(q,w,.90) for q in X[:,m.nw:].T])
        s[3]=old.quant(X[:,m.nw+3],w,.5)
        C[:-1,:-1]=m.covariance(s)
    elif case=='double':
        C[:j,:j]*=4.
    elif case=='night':
        grav=d['cams']=='GRAVITY';day=d['ti'].astype(int)
        C[:j,:j]+=.1**2*np.kron((day[:,None]==day)&np.outer(grav,grav),np.eye(2))
    elif case=='noGaia':keep[j:j+m.ng]=False
    elif case=='noHip':keep[j+m.ng:j+m.ng+m.nh]=False
    initial=np.vstack([m.A,np.zeros((1,m.A.shape[1]))])
    def raw(x):return np.r_[m.y-m.predict(x,h)[0],d['ma']-x[u]]
    def refit(x,ex=None,delta=0.):
        off=np.column_stack([initial,ex])if ex is not None else initial
        proj,_,_=l.whiten(off,C,raw(x),keep)
        def fn(a):
            try:return proj@(raw(a)-delta)
            except ValueError:return np.full(len(proj),1.e6)
        fit=least_squares(fn,x,x_scale='jac',max_nfev=480,ftol=1.e-10,xtol=1.e-10)
        return fit.x,fit.fun@fit.fun,fit.success
    x,val,ok=refit(x0);assert ok
    J=old.derivative(lambda xx:-raw(xx),x)
    V,r,info=l.whiten(np.c_[J,initial],C,raw(x),keep)
    assert val-r@r<1.e-3*max(1.,val)
    part=m.predict(x,h)[1];ma,mb,mc,plx=part[4:8]
    def star(p):return matrices(m,p,True)
    if not eA:
        tmp=star(100.)[0]
        ref=old.rawstar(m,np.array([.01]))[0]
        np.testing.assert_allclose(tmp[:,:4],ref[:,:4],atol=1.e-11)
        np.testing.assert_allclose(tmp[:,4],-ref[:,5],atol=1.e-11)
        np.testing.assert_allclose(tmp[:,5],ref[:,4],atol=1.e-11)
    periods=np.array(([100.,500.] if task!=3 else [800.,1000.]) if pilot else (focus if case.startswith('ecc')else l.P))
    duration=np.ptp(np.r_[d['ti'],d['tg'],d['tr']])
    steps=math.ceil(3*.099*duration)*(oversample//3)
    grid=np.unique(np.r_[1./np.linspace(.001,.1,steps+1),l.P])
    if pilot:grid=np.unique(np.r_[grid[::28],periods])
    other=l.bank(V,star,grid)
    print(case,len(grid),'calendar prepared',round(time.perf_counter()-started,1),flush=True)
    reports=[]
    for p in periods:
        B=matrices(m,p,False)[0];scale=l.scale(mb,plx,p)
        row=dict(trial=index,task=task,system=m.k,case=case,oversample=oversample,eA=eA,phaseA=phaseA,
                 eB=eB,phaseB=phaseB,period=p,mb=mb,parallax=plx,k=scale,**info)
        X=V@B
        envelope=l.envelope(X,r,other,grid,scale)
        assert envelope['resolved']==1
        row.update(envelope)
        for key,comp in [('absent',None),('same',p),('opposing',envelope['worst'])]:
            A=None if comp is None else star(comp)[0]
            est,w=l.fixed(X,r,scale,None if A is None else V@A)
            assert est['rank']==4
            row[key]=est['upper_mj'];row[key+'_lo']=est['lower_mj']
            row[key+'_gain']=est['gain']
            if key=='opposing':assert abs(envelope['envelope_mj']/est['upper_mj']-1.)<.002
            if p in focus:
                _,q0,done=refit(x,B if A is None else np.c_[B,A])
                _,q1,done1=refit(x,A,B@w[1])
                row[key+'_edge']=q1-q0
                row[key+'_ok']=int(done and done1)
        row['union']=max(row['absent'],row['envelope_mj'])
        reports.append(row)
        if p in focus:print(round(p,2),round(row['union'],4),round(time.perf_counter()-started,1),flush=True)
    tag=('stress_probe_'if pilot else 'stress_')+str(index)
    l.emit(tag,reports)
if __name__=='__main__':solve()
