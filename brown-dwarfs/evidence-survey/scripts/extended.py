"""Longer integrations for the principal hypotheses and problematic calibration cases."""
from dynamics import *
def cases():
    both=('main','slice')
    return [('206893',2,both,'peak',100),('206893',2,('fixed',),'fixed',100),
            ('206893',0,both,'null',100),('206893',2,both,'complement',100),
            ('4747',2,('coldG',),'coldG',50),('4747',2,('binary',),'binary',50),
            ('4747',2,both,'ordinary',50),('190406',2,both,'ordinary',50)]
def main(i,n=48):
    slot=i%len(cases());chunk=i//len(cases())
    k,j,folders,tag,cycles=cases()[slot]
    h=HOSTS[j];m=Model(k)
    X,M,w,z,*_=load(k,j,folders)
    lo=(M[:,8]>=470)&(M[:,8]<=540)
    if tag=='peak':w*=lo
    if tag=='complement':w*=~lo
    seed=784661+i
    rng=np.random.default_rng(seed)
    q=rng.choice(len(w),p=w/w.sum(),size=n)
    rows=[]
    o=orbit_values(X,M,h,m.nw,0) if h else {}
    for r,id0 in enumerate(q):
        a=dict(hd=k,model=j,mode=tag,seed=seed,chunk=chunk,index=id0,cycles=cycles,r=r,mb=M[id0,5],aB=M[id0,0],eB=M[id0,1])
        for name,val in o.items():a[name]=val[id0]
        t0=time.time();res=run_one(m,X[id0],h,M[id0],cycles,checks=cycles*16,cap=22000)
        a.update(res);a['sec']=time.time()-t0
        if r==0:
            test=run_one(m,X[id0],h,M[id0],cycles,1.e-11,cycles*16,22000)
            a.update(refined=test['status'],refined_de=test['de'])
        if r%5==0:print(slot,chunk,r,res['status'],res['wide_cycles'],a['sec'],flush=True)
        rows.append(a)
    write('extended_%02d'%i,rows)
if __name__=='__main__':main(*[int(t) for t in sys.argv[1:]])

