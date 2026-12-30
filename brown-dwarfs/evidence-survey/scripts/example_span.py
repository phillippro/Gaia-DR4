"""Two independent tolerances over 100,000 years for fixed examples.
Export observation-space predictions and offsets for an offline audit.
"""
import os,sys,csv,time
import numpy as np
import host_linear as l
mode=sys.argv[1];sys.argv=[sys.argv[0],'7']
import identifiable as old
from trajectory import direct,run_one,initialize,rebound
def rows(name):
    with (l.R/(name+'.csv')).open()as fp:return list(csv.DictReader(fp))
def state(j):
    r,=rows('example_'+str(j))
    assert r['N_ok']=='1' and int(r['job'])==j
    h=r['model'].replace('0','')
    return r,h,np.array([float(r['N_x'+str(i)])for i in range(16+7*len(h))])
def export(m,C,keep):
    y=np.r_[m.y,m.d['ma']]
    H=np.vstack([m.A,np.zeros((1,m.A.shape[1]))])
    buckets=np.r_[np.where(np.repeat(m.d['bb'],2),'B-A','c-A'),
                  np.repeat('GaiaAL',m.ng),np.repeat('Hip',m.nh),
                  ['RV_'+str(m.d['ins'][i]) for i in m.d['ii']],['mass']]
    observed=np.r_[np.repeat(m.d['ti'],2),m.d['tg'],m.d['tr'],0.]
    W,_,_=l.whiten(H,C,y,keep)
    assert buckets.shape==observed.shape==y.shape
    ids=[];pred=[];states=[]
    for t in rows('held_spectra'):
        j=int(t['job']);r,h,x=state(j)
        z=np.r_[direct(m,x,h,eps=1.e-11),x[12]]
        v=W@(y-z);chi=v@v
        assert abs(chi-float(r['N_chi']))<1.e-5
        s,_,_=initialize(m,x,h)
        states.extend([dict(job=j,order=i,mass=p.m,x=p.x,y=p.y,z=p.z,vx=p.vx,vy=p.vy,vz=p.vz)
                       for i,p in enumerate(s.particles)])
        pred.append(z);ids.append(j)
    assert len(ids)==50
    d=m.d
    np.savez_compressed(l.R/'direct_data.npz',y=y,H=H,C=C,keep=keep,buckets=buckets,
             observed=observed,ids=ids,pred=pred,ti=d['ti'],tg=d['tg'],tr=d['tr'],
             bb=d['bb'],scan=d['H'][:,:2],pf=d['pf'],epoch=m.t0)
    l.emit('direct_states',states)
    print('Exported',len(ids),len(y),np.unique(buckets,return_counts=True))
def span(m):
    selected=[0]+[int(t['job']) for t in rows('held_spectra') if t['model']=='AB' and t['status']=='retained'
                and float(t['delta_total'])<=2.]
    assert selected==[0,12,13,21,22,24,38,40,45,47,49],selected
    k=int(os.environ['SLURM_ARRAY_TASK_ID'])
    j=selected[k%len(selected)]
    r,h,x=state(j)
    assert r['status']==r.get('tight_status','retained')=='retained'
    meta=m.predict(x,h)[1]
    eps=(1.e-9,1.e-11)[k//len(selected)]
    print(k,j,eps,'starting',flush=True)
    start=time.perf_counter()
    u=run_one(m,x,h,meta,cycles=100000./float(r['wide_yr']),epsilon=eps,checks=100000,cap=1.e9)
    assert abs(u['planned_yr']-100000.)<1.e-5
    row=dict(job=j,task=k,version=rebound.__version__,tsec=time.perf_counter()-start,**u)
    l.emit('span_'+str(k),[row])
    print(row,flush=True)
if __name__=='__main__':
    m,x,h,H,C,keep,version,chi=old.model()
    if mode=='export':export(m,C,keep)
    elif mode=='long':span(m)
    else:raise ValueError(mode)
