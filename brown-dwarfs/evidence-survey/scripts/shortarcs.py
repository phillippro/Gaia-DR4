"""What can two images support? Integrate B's prior without claiming a period.
The early and late SPHERE measurements have two simultaneous filter reductions
in two systems. The primary fits keep one, followed by alternate-image checks
where indicated. Both filters never count as independent epochs.
"""
import additional as old
from additional import *
from check_model import validate
KEYS=['176535','112863','206505']
N=len(KEYS)
def verify():
    rows=[]
    for k in KEYS+['4113']:
        print('validate',k,flush=True)
        q=validate(k);m=Model(k)
        if k in KEYS:
            assert m.ni==2 and not m.isgr.any()
            x,L,W,Q,c,ok=design(m)
            assert ok
            s=sample.Posterior(m,'AB')
            q.update(jac=s.verify(),chi=c)
        rows.append(q)
    write('shortarc_checks',rows)
def run(idx):
    rep,t=divmod(idx,5*N);j,i=divmod(t,N)
    sample.run(KEYS[i],j,879201+idx,[560,690,925][rep],['rwalk','rslice','rwalk'][rep],
        [1.,.94,1.06][rep],'base',None,'shortarc',.064,72+rep*10)
def summary(idx):
    k=KEYS[idx];m=Model(k)
    rows=[];rj=[]
    for j,h in enumerate(HOSTS):
        x,meta,w,z,Z,E=load(k,j,['shortarc'],3)
        a=dict(hd=k,model=j,logz=z,mass50=quant(meta[:,5],w,.5),a50=quant(meta[:,0],w,.5),
               plx50=quant(meta[:,7],w,.5),ess=ess(w),spread=np.ptp(Z),z1=Z[0],z2=Z[1],z3=Z[2])
        a['delta']=z-rows[0]['logz'] if rows else 0.
        for n,l in enumerate(h):
            o=orbit_values(x,meta,h,m.nw,n)
            rec=dict(hd=k,model=j,idx=n,side=l)
            for key in ['p','m','e','alpha','K','i']:
                for t,v in zip(['16','50','84'],quant(o[key],w,[.16,.5,.84])):rec[key+t]=v
            if l=='B':
                t=np.log(o['p']/10.)/np.log(100.)
                b=np.histogram(t,np.linspace(0.,1.,11),weights=w)[0]
                rec.update(pmax=max(b),pmin=min(b),p025=quant(o['p'],w,.025),
                     p975=quant(o['p'],w,.975),period_kl_nats=np.sum(b*np.log(np.maximum(b,1.e-18)*10.)),
                     fraction_apo=w@(o['apo']<o['limit']))
            rj.append(rec)
        rows.append(a)
    write('shortarc_summary_'+k,rows);write('shortarc_orbits_'+k,rj)
if __name__=='__main__':
    if sys.argv[1]=='check':verify()
    elif sys.argv[1]=='summary':summary(int(sys.argv[2]))
    else:run(int(sys.argv[1]))
