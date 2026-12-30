"""Stress test matched local draws over ±100 kyr. Keep the same periods,
line-of-sight amplitudes and phases when changing the relative node.
No orientation or long survival condition is used to choose draws.
"""
from mutual_local import *
import time
def run(ix,batch,nfull,yr=100000):
    j,k=divmod(ix,4)
    j,angle=divmod(j,2)
    key=names[k+1]
    v,q,ref=selection(key)
    assert abs(q[1])+abs(q[2])<1.e-14
    # Use the first nfull unit-scale draws inside the same velocity region.
    # Leave the subsequent integration columns completely out of selection.
    pool=[]
    for a in range(4):
        f=base/f'local_{key}_1000_{a:03d}.csv'
        g=list(csv.DictReader(f.open()))
        pool.extend(r for r in g if float(r['scale'])==1. and r.get('fit')=='1')
        if len(pool)>=nfull:break
    assert len(pool)>=nfull
    pool.sort(key=lambda x:int(x['ix']))
    start=j*batch;out=[]
    for i in range(start,min(nfull,start+batch)):
        r=pool[i]
        a=np.array([float(r['param%d'%h]) for h in range(len(v))])
        x=decode(a)
        # Alternating signed nodal shifts. No readjustment of mass or phase.
        theta=angle*10*(1 if i%2==0 else -1)
        q2=(*q[:3],q[3]+np.deg2rad(theta))
        rv=profile(a,q2,np.r_[tt,tnew],1.e-10)
        if rv is not None:
            val,z=chi(rv[:len(tt)])
            if not angle:assert abs(val-float(r['chi']))<.01
        else:val=np.inf
        changed=np.isfinite(val) and val<ref+12.
        d=dict(key=key,idx=i,ix=r['ix'],node_change=theta,P=a[0],K=a[1],Pin=a[3],Kin=a[4],years=yr,chi_base=r['chi'],
               ref_chi=ref,chi=val,close=int(changed),old_both=r['both'],old_clean=int(r['encounters']=='0'))
        if rv is not None:d.update({'V%d'%k:t for k,t in enumerate(rv[len(tt):]-np.mean(rv[len(tt):]))})
        for dt,side in ((yr,'ahead'),(-yr,'behind')):
            test=checkspan(x,q2,dt)
            d.update({side+'_'+k:w for k,w in test.items()})
        d.update(retain=int(d['ahead_retained'] and d['behind_retained']),
                 clean=int(d['ahead_approach']==d['behind_approach']=='none'))
        out.append(d)
        print(key,i,val,d['retain'],d['clean'],flush=True)
    assert out
    write_rows('nearby_%s_%d_%d_%d'%(key,angle,yr,j),out)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

