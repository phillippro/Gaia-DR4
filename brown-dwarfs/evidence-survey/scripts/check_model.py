"""Regression tests use the sealed model and an independently whitened dense covariance."""
from joint import *
import csv,time
def validate(k):
    m=Model(k)
    s=m.old.copy()
    with np.load(D/'validation'/f'{k}_old.npz') as v:
        y,p,per=v['pred'],v['probe'],v['periods']
    z0=m.predict(m.w0)[0];diff=[abs(z0-y[0]).max()]
    value,data=m.score(m.w0,s=s)
    dc=abs(data[14:17].sum()+data[22]-m.d['old_chi'])
    assert dc<2.e-5
    ll=[];ld=[];samples=[]
    for j,h in enumerate(HOSTS):
        x=m.w0.copy()
        for i,t in enumerate(h):
            x=np.r_[x,inner(*p[4*i:4*i+4],per[i],t,m.w0)]
        if h in ('A','B','AB'):
            a=m.predict(x,h)[0]-z0
            if h=='AB':a-=y[1]
            diff.append(np.max(abs(a-y[j])))
        for u in (s,m.standard,m.standard*np.r_[[9.,2.,2.,2.3,5.,1.3],np.ones(m.nj)*1.2]):
            Y=m.score(x,h,u)
            _,dets,ys=m.chi(x,u,h)
            z,b=m.batch(np.r_[x,u][None,:],h)
            ll.extend([abs(Y[0]-ys),abs(Y[0]-z[0])]);ld.append(abs(Y[1][17:20].sum()-dets))
            assert np.isfinite(Y[0]) and max(abs(Y[1]-b[0]))<1.e-9
        if j==3:
            z=np.tile(np.r_[x,m.standard],(1000,1));a=time.perf_counter()
            m.batch(z,h,False);dt=time.perf_counter()-a
    assert max(ll)<2.e-5 and max(ld)<1.e-6 and max(diff)<1.e-8,(k,ll,ld,diff)
    return dict(hd=k,max_pred_delta=max(diff),old_chi_diff=dc,dense_logL_diff=max(ll),logdet_diff=max(ld),us_per_AB=dt*1000.)
if __name__=='__main__':
    rows=[validate(k) for k in IDS]
    for r in rows:print(r)
    import sys
    with open(sys.argv[1] if len(sys.argv)>1 else D/'validation'/'math.csv','w') as v:
        w=csv.DictWriter(v,rows[0].keys());w.writeheader();w.writerows(rows)

