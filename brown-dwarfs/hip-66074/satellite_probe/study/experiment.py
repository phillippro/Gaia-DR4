"""Propagate the four-body baseline and all five-body trials at the original epochs."""
import argparse,ctypes as ct,math,time
from pathlib import Path
import numpy as np
from shared import ROOT,RES,MJ,N,SITES,TEST,check,jobs,file_for,store,digest
from model import Model,arr,ptr
from direct import predict

lib=ct.CDLL(str(ROOT/"tmp/five.so"))
lib.trajectory_five.restype=None
TOL=1.e-7

def five(m,p,b,x,tol=TOL):
    n=len(p)
    assert m.s=="g" and m.n==221 and m.nr==136 and m.k==16
    assert n>0 and p.shape==(n,30) and b.shape==(n,11) and x.shape==(n,9)
    assert ((p[:,11]>0.)&(p[:,18]>0.)&(p[:,19]>0.)&(p[:,19]==p[:,28])).all()
    assert np.isin(x[:,0],[1.,2.]).all() and np.all(x[:,1]>=0.)and np.all(x[:,2]>0.)
    D=m.d
    res=np.empty((n,357))
    err=np.empty((n,4))
    diag=np.empty((n,12))
    args=[arr(v)for v in (D["rotation"],np.c_[D["observations"],D["observer"]],D["rv"],p,b,x,res,err,diag)]
    lib.trajectory_five(n,min(n,m.threads),m.n,m.nr,ct.c_double(tol),*map(ptr,args))
    assert min(err[:,0])>=0. and all(np.isfinite(v).all()for v in (res,err,diag))
    # A and B Gaia transits, two emitting components of B at each position,
    # and the 136 velocity measurements on A alone.
    assert (diag[:,11]==86+2*(79+56)+136).all()
    assert np.max(diag[:,:5])<1.e-9
    mass=np.where(x[:,0]==1,p[:,1],p[:,18])
    np.testing.assert_allclose(diag[:,5]**3,mass/MJ*(x[:,2]/365.25)**2,rtol=1.e-10,atol=0.)
    return res,err,diag

def inputs(job):
    state=file_for(job,"states")
    with np.load(state)as q:
        p=q["p"];b=q["b"];x=q["x"]
        assert np.all(x[:,1]==1.)and np.isin(x[:,2],TEST).all()
        for a in SITES:
            for k in TEST:
                assert np.sum((x[:,0]==a)&(x[:,2]==k))in (0,N)
        return p,b,x,digest(state.read_bytes())

def groups(x):
    for host in SITES:
        for period in TEST:
            take=np.flatnonzero((x[:,0]==host)&(x[:,2]==period))
            if len(take):
                assert len(take)==N
                yield host,period,take

def benchmark(m,job):
    p,b,x,_=inputs(job)
    select=[ix[0]for h,t,ix in groups(x)]
    for j in select:
        s=slice(j,j+1)
        t0=time.monotonic()
        base,_=predict(m,p[s],b[s],TOL)
        t1=time.monotonic()
        y,e,d=five(m,p[s],b[s],x[s])
        t2=time.monotonic()
        z=x[s].copy();z[:,1]=0.
        null,_,_=five(m,p[s],b[s],z)
        t3=time.monotonic()
        tight,_,_=five(m,p[s],b[s],x[s],TOL*.01)
        print("timing",x[j,:3],np.round([t1-t0,t2-t1,t3-t2,time.monotonic()-t3],3),
              "diag",d.round(7),"energy",e.max(0),flush=True)
        print("zero",abs(base-null).max(),"tight",abs(y-tight).max(),flush=True)
        assert np.max(abs(y-tight))<.002 and np.max(abs(base-null))<.002

def compute(m,job):
    p,b,x,h=inputs(job)
    path=file_for(job,"trajectories")
    start=time.monotonic()
    if path.exists():
        with np.load(path)as z:
            assert str(z["sha"])==h and float(z["tol"])==TOL
            assert z["y5"].shape==z["y4"].shape==(len(p),m.n+m.nr)
        print("validated stored trajectories",job["seed"],flush=True)
        return
    temp=ROOT/"tmp"/"blocks"/str(job["seed"])
    temp.mkdir(exist_ok=True,parents=True)
    y4=[];y5=[];e4=[];e5=[];d5=[]
    for lo in range(0,len(x),8):
        hi=lo+8
        file=temp/(str(lo)+".npz")
        if not file.exists():
            pr,br,xr=p[lo:hi],b[lo:hi],x[lo:hi]
            a,c=predict(m,pr,br,TOL)
            v,d,diag=five(m,pr,br,xr,TOL)
            store(file,y4=a,e4=c,y5=v,e5=d,diag=diag,sha=h,tol=TOL)
        with np.load(file)as z:
            assert str(z["sha"])==h and float(z["tol"])==TOL
            for t,k in zip((y4,e4,y5,e5,d5),("y4","e4","y5","e5","diag")):t.append(z[k])
        print("integrated",job["seed"],hi,len(p),str(int(x[lo,2]))+"d",round(time.monotonic()-start,2),"s",flush=True)
    store(path,y4=np.vstack(y4),e4=np.vstack(e4),y5=np.vstack(y5),e5=np.vstack(e5),diag=np.vstack(d5),sha=h,tol=TOL)
    print("completed five-body group",job["name"],job["seed"],len(p),flush=True)

def controls(m,job):
    p,b,x,h=inputs(job)
    path=file_for(job,"trajectories")
    with np.load(path)as z:
        assert str(z["sha"])==h and float(z["tol"])==TOL
        y4=z["y4"];y5=z["y5"];e5=z["e5"]
    row=[];first=[]
    for host,period,ix in groups(x):
        high=np.max(abs(y5[ix,:m.n]-y4[ix,:m.n]),axis=1)
        first.append(ix[0])
        row.extend([ix[0],ix[np.argmax(high)],ix[np.argmax(e5[ix,0])]])
    first=np.array(first);sel=np.unique(row)
    y,e,diag=five(m,p[sel],b[sel],x[sel],TOL)
    np.testing.assert_allclose(y5[sel],y,rtol=0.,atol=1.e-7)
    t4,a4=predict(m,p[sel],b[sel],TOL*.01)
    t5,a5,s5=five(m,p[sel],b[sel],x[sel],TOL*.01)
    extra=x[first].copy();extra[:,1]=0.
    null,_,_=five(m,p[first],b[first],extra,TOL)
    store(file_for(job,"controls"),first=first,zero=null,sel=sel,t4=t4,t5=t5,e4=a4,e5=a5,diag=s5,sha=h)
    print("controlled",job["seed"],"tight",len(sel),"zero",len(first),flush=True)

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage",choices=("benchmark","integrate","controls"))
    cli.add_argument("--threads",type=int,default=1)
    cli.add_argument("--seeds",nargs="+",type=int)
    args=cli.parse_args()
    assert args.threads>0
    check()
    m=Model("g",args.threads,sky="gpGrid")
    assert (m.d["rv"][:,0]==0.).all()
    if args.stage=="benchmark":benchmark(m,next(jobs()))
    else:
        selected=args.seeds or [j["seed"]for j in jobs()]
        assert set(selected)<={j["seed"]for j in jobs()}
        for j in jobs():
            if j["seed"]in selected:
                (compute if args.stage=="integrate"else controls)(m,j)

