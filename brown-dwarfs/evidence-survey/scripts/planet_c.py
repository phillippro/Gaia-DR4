"""Prediction-only distributions for HD 206893 c in the archived fields.

Use saved importance weights from the interacting, seasonal model with
the original inputs. The measured aliases and the acquisition offsets are
read only after predicting true positions. Do not infer an astrometric
measurement by selecting a noise peak near an ephemeris. c−B has no
instantaneous A wobble. For pointings at different times B and c must be
evaluated at their respective observation times.
"""
from hierarchy_direct import *
import csv
def loc():
    files=sorted((D/'gravity').glob('hd206_groups_*.csv'))
    return [r for path in files for r in csv.DictReader(path.open()) if r['body']=='c']
def predicted(i):
    k,j,pr,tag,hill=specs()[i]
    m=Model(k,data=setup1(k,tag));h=HOSTS[j]
    X,M,w,z,Z,E=load(k,j,['scale%02d'%i],2)
    with np.load(O/'nbody'/('orbit_noise_%02d.npz'%i)) as p:
        x=X[p['ix']].copy()
        x[p['shift'],:m.nw]+=p['delta']
        w=probability(p['lw'])
    # Remove zero weight rejected draws only.
    ok=w>0.;x=x[ok];w=w[ok];w/=w.sum()
    plan=loc()
    t=np.array([float(q['epoch']) for q in plan])
    fid=np.flatnonzero(np.floor(t)==60127)[0]
    ref=60127.219803138876
    t=np.r_[t,ref]
    out=np.empty((len(x),len(t),10))
    for l,r in enumerate(x):
        b,a,v,c=direct(m,r,h,epoch=t,with_c=True)
        # True displacements of A are shared. The check c−B references B
        # at the c times, while the 2023 differential uses a different time.
        np.testing.assert_allclose(c-b,(c+a)-v,atol=1.e-10)
        out[l]=np.c_[c[:,:2],b[:,:2],c[:,:2]-b[:,:2],a[:,:2],c[:,2],b[:,2]]
    names=['E','N','BE','BN','dE','dN','AE','AN','rv_cA','rv_BA']
    values=[]
    for n,item in enumerate(plan):
        key=item['name']
        u=out[:,n]
        row=dict(slot=i,model=j,preset=pr,night=item['night'],epoch=t[n],n=len(w),ess=ess(w))
        for s,v in zip(names,u.T):
            for index,num in zip(['05','16','50','84','95'],quant(v,w,[.05,.16,.50,.84,.95])):row[s+index]=num
        mu=w@u[:,:2];cov=np.cov(u[:,:2].T,aweights=w)
        row.update(meanE=mu[0],meanN=mu[1],sE=np.sqrt(cov[0,0]),sN=np.sqrt(cov[1,1]),rho=cov[0,1]/np.sqrt(np.prod(np.diag(cov))))
        if n==fid:
            y=u[:,:2]-out[:,-1,2:4]
            for label,v in zip(['CEminusBE','CNminusBN'],y.T):
                for index,val in zip(('16','50','84'),quant(v,w,[.16,.5,.84])):row[label+index]=val
        fiber=np.array([float(item['east']),float(item['north'])])
        row.update(fiberE=fiber[0],fiberN=fiber[1],near_axis=w@(np.linalg.norm(u[:,:2]-fiber,axis=1)<30.))
        # Purely descriptive comparison. The best point on the ADP map
        # has not been selected for agreement and is never fed back.
        path=D/'gravity'/('locate206_'+key+'.csv')
        if path.exists():
            r=next(q for q in csv.DictReader(path.open()) if q['variant']=='nominal' and q['mode']=='file')
            peak=np.array([float(r['east']),float(r['north'])])
            distance=np.linalg.norm(peak-u[:,:2],axis=1)
            row.update(peak_E=peak[0],peak_N=peak[1],peak_score=r['score'],separation=quant(distance,w,.5),
               hit_1=w@(distance<=1.),hit_3=w@(distance<=3.),hit_5=w@(distance<=5.))
        values.append(row)
    write('planetc_%02d'%i,values)
    dest=O/'nbody'/('c_probs_%02d.npz'%i)
    np.savez_compressed(dest,w=w,out=out,t=t,names=names,x=x)
    print(i,values[fid],flush=True)
if __name__=='__main__':predicted(int(sys.argv[1]))
