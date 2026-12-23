"""Per-transit and per-spectrum diagnostics, in-sample. Use the 3 primary SMC populations."""
from compare import *

def audit(star,kind):
    M0[star]=MS[star]
    m=Model(star,kind)
    tag=f'{star}{kind}_dark'
    disks=sorted(Path('runs').glob('direct_'+tag+'_*.npz'))
    assert len(disks)==3
    d=[np.load(f) for f in disks]
    w=np.repeat(normw(np.array([f['z'] for f in d])),len(d[0]['u']))/len(d[0]['u'])
    rng=np.random.default_rng(153)
    u=np.vstack([f['u'] for f in d])
    u=resample(u,w,4096,rng)
    parts=[params(m,x,rng) for x in np.array_split(u,8)]
    p={k:np.concatenate([b[0][k] for b in parts]) for k in parts[0][0]}
    al,v=[np.concatenate([b[k] for b in parts]) for k in (3,4)]
    # The profile matrix maps a row-vector residual to residuals after GLS of X.
    r=(m.y-(al+m.f)*p['pi'][:,None])@m.profile
    modelv=v+p['gamma'][:,None]
    floors={'APOGEE':.15,'RAVE':1.,'GaiaRVS':.30}
    for name in m.offset_pr:
        modelv[:,m.ins==name]+=p[name][:,None]
    dr=m.v-modelv
    data=[]
    for typ,t,y,err,res in [('AL',m.t,m.y,m.sig,r),('RV',m.tr,m.v,m.err,dr)]:
        for j,tt in enumerate(t):
            lo,med,hi=np.quantile(res[:,j],[.16,.5,.84])
            ins=m.ins[j] if typ=='RV' else 'GaiaAL'
            offset=np.median(p[ins]) if ins in m.offset_pr else 0.
            if typ=='AL':
                sig=np.median(p['astscale'])*err[j]
            else:
                sig=np.sqrt(err[j]**2+floors[ins]**2+np.median(p['jit'])**2)
            data.append(dict(job=tag,series=typ,inst=ins,transit=str(m.tid[j]) if typ=='AL' else '',year=tt+2017.5,observed=y[j],offset50=offset,err_input=err[j],err_scaled=sig,fit50=y[j]-med,oc16=lo,oc50=med,oc84=hi,oc_over_err=med/sig))
    times=np.arange(2009.1 if star==12 else 2014.4,2020.21,.05)
    curves=epoch_rv(m,u,times-2017.5)+p['gamma'][:,None]
    grid=[dict(job=tag,year=tt,v16=lo,v50=mid,v84=hi) for tt,(lo,mid,hi) in zip(times,np.quantile(curves,[.16,.50,.84],axis=0).T)]
    # Radii and roll angles are directly recoverable from these unit-cube samples.
    df=pd.DataFrame(u[:1024],columns=['u'+str(j) for j in range(m.ndim)])
    for k in ['m1','pi','astscale','jit','gamma','APOGEE','RAVE']:
        if k in p:df[k]=p[k][:1024]
    df.to_csv('results/'+tag+'_state.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    return data,grid
if __name__=='__main__':
    obs=[];model_v=[]
    for a,k in [(12,'L'),(12,'H'),(17,'L')]:
        d,t=audit(a,k);obs.extend(d);model_v.extend(t)
    frame=pd.DataFrame(obs)
    for j,block in frame.groupby(['job','series']):
        print(j,len(block),np.sqrt((block.oc50**2).mean()),abs(block.oc_over_err).max())
    frame.to_csv('results/observed.csv',index=False,float_format='%.12g')
    pd.DataFrame(model_v).to_csv('results/model_velocity.csv',index=False,float_format='%.12g')
