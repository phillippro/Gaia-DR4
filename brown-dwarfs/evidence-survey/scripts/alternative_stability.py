"""Independent stability checks for apocentre-constrained and dual-host posteriors."""
from dynamics import *
def targets():
    return [('4747',2,['hill01'],'base_040',50),('4747',2,['hill04'],'tight_040',50),
        ('4747',2,['hill07'],'tight_070',50),('4747',2,['hill09'],'relax22_040',50),
        ('4747',2,['hill11'],'relax23_040',50),('206893',3,['period07'],'AB_500',100),
        ('206893',3,['fixed'],'AB_277',100),('206893',1,['main','slice','third'],'A',100)]
def main(i,n=48):
    k,j,folders,tag,cycles=targets()[i%len(targets())]
    h=HOSTS[j];m=Model(k);rng=np.random.default_rng(701710+i)
    X,M,w,z,*_=load(k,j,folders,minruns=2)
    pick=rng.choice(len(w),size=n,p=w)
    props=orbit_values(X,M,h,m.nw,len(h)-1)
    out=[]
    for r,id0 in enumerate(pick):
        a=dict(hd=k,model=j,mode=tag,seed=701710+i,index=id0,cycles=cycles,r=r,
               mb=M[id0,5],aB=M[id0,0],eB=M[id0,1])
        for name,val in props.items():a[name]=val[id0]
        if j==3:a.update(PA=M[id0,8],mA=M[id0,9])
        t0=time.time()
        z=run_one(m,X[id0],h,M[id0],cycles,checks=cycles*16,cap=22000)
        a.update(z);a['sec']=time.time()-t0
        if r==0:
            v=run_one(m,X[id0],h,M[id0],cycles,epsilon=1.e-11,checks=cycles*16,cap=22000)
            a.update(refined=v['status'],refined_de=v['de'])
        out.append(a)
        if r%5==0:print(k,tag,r,a['status'],a['sec'],flush=True)
    write('dynamics_more_%02d'%i,out)
if __name__=='__main__':main(*[int(v) for v in sys.argv[1:]])
