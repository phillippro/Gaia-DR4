"""Multi-period route, aliases, old decisions, and duplicate periods. Uses only historical development data."""
from bench import top_different
from peaks import V,R,M,array,make,read,obs,seeds,np,pd,labels,KEYS,version4
def run():
    k=read(R/'science/layout.csv')[0]
    d=obs(R/'field')[k['source_id']]
    a=array(d);x,_=make(k,d)
    p=np.array([7.,9.,80.,181.2,365.25,900.,3500.,6460.])
    c=np.arange(len(p))%2
    ss,ch=seeds(a,x[:len(p)],p,c)
    assert ss.shape==(8,12) and set(ch.ravel())=={0,1}
    for name,v in {'half':p/2,'double':p*2,'annual_plus':1/(1/p+1/365.25),
                'annual_minus':1/np.maximum(np.abs(1/p-1/365.25),1/6500)}.items():
        np.testing.assert_allclose(ss[:,labels.index(name)],np.clip(v,7.,6500.))
    assert np.min(np.abs(1/ss[:,2]-1/ss[:,3])*365.25*np.ptp(a[:,0]))>.5999
    q=top_different(np.array([[20.,19.9,25.,30.],[20.,19.9,32.,np.nan]]),
        np.array([[1,.99,.9,.8],[.3,.9,.32,-1]]),k=3)
    np.testing.assert_allclose(q,[[20.,25.,30.],[19.9,32.,np.nan]],equal_nan=True)
    old=pd.read_parquet(V/'development_features.parquet')
    cal=pd.read_parquet(V/'calibration.parquet').iloc[:800]
    v=cal[KEYS].merge(old,on=KEYS,validate='one_to_one')
    u=version4(v)
    for k in ['hy_period','hy','hy_peak','r_raw','r_clean','r_oo']:
        np.testing.assert_allclose(cal[k],u[k],rtol=1e-12,atol=1e-12)
    print('Alias, annual singularity, distinct maxima, filtering, 800 archived predictions verified')
if __name__=='__main__':run()
