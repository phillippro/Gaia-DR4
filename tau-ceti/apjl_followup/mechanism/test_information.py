"""Fixed tests of the empirical and information-based brightness functions.

See Information.md for chronology, eligibility and interpretation.
"""
from external import matrix,huber,primary,table_of,RAW,one,parse_qs,urlsplit
from scans import *
from levels import central
from reserve import reserve
from scipy.optimize import least_squares
MODELS=['zero','line','curve','bright','information']

def validation():
    ids,work=reserve()
    f=tab(ROOT/'out/field_frame.tsv')
    f=f[f.source_id.isin(ids)].copy().rename(columns={'phot_g_mean_mag':'G'})
    for nm,vars in [('bright6',['parallax','astrometric_n_good_obs_al']),('rvflags',['radial_velocity'])]:
        f=f.merge(pd.read_csv(ROOT/'raw'/(nm+'.csv'),dtype=KEYS)[['source_id']+vars],on='source_id',validate='1:1')
    f=f.merge(primary(),on='source_id',validate='1:1').assign(subset='reserve')
    assert len(f)==len(ids) and not set(ids)&set(load('test_predictions').source_id)
    assert not set(ids)&set(load('stars').source_id)
    f=f.set_index('source_id',drop=False)
    h=[]
    for key,link in work.items():
        sidset=parse_qs(urlsplit(link).query)['ID'][0].split(',')
        for sid,g in table_of(RAW/(key+'.csv'),sidset):
            h.append(one(f.loc[sid],g))
        print('Reduced',len(h),'of',len(ids),'reserved stars.',flush=True)
    r=save('reserve_fits',h)
    assert r.source_id.is_unique and set(ids)==set(r.source_id)
    print(r.groupby('status').size())
    return r[r.status=='ok'].copy()

def design_fns(t,curve):
    X=matrix(t.g_model,t.nu)
    g=t.g_model.to_numpy()
    assert np.min(g)>=curve.g.min() and np.max(g)<=curve.g.max()
    A=np.interp(g,curve.g,curve.amplification)
    return {'line':X[:,:4],'curve':X,'bright':np.c_[X[:,:4],np.minimum(g-4.,0.)**2],
            'information':np.c_[X[:,:4],A-1.]}

def calibration():
    train=load('levels').query('selection=="sat"').merge(load('stars')[['source_id','g_model','nu','G','role']],on='source_id',validate='1:1')
    train=train[(train.role=='field')&(train.G<5)]
    assert len(train)==391
    response=load('information_curve')
    out=[]
    for name,X in design_fns(train,response).items():
        for key in ['common','delta']:
            y=train[key].to_numpy()
            b=huber(X,y)
            alt=least_squares(lambda a:X@a-y,np.zeros(X.shape[1]),jac=lambda a:X.copy(),loss='huber',
                          f_scale=150.,gtol=1.e-10,xtol=1.e-12,ftol=1.e-12,max_nfev=1200)
            assert alt.success
            np.testing.assert_allclose(X@b,X@alt.x,atol=.015)
            out.append(dict(model=name,quantity=key,n=len(y),**dict(zip(['intercept','nu','nu2','g','term'],b))))
    return pd.DataFrame(out)

def compare(t,a):
    curve=load('information_curve')
    r=t[['source_id','subset','G','g_model','nu','common','delta']].copy()
    r['amplification']=np.interp(t.g_model,curve.g,curve.amplification)
    for key in ['common','delta']:
        r[key+'_zero']=0.
        for name,X in design_fns(t,curve).items():
            co=a[(a.model==name)&(a.quantity==key)]
            v=co[['intercept','nu','nu2','g','term']].to_numpy().ravel()
            assert len(co)==1
            r[key+'_'+name]=X@v[:X.shape[1]]
            if name in ['curve','line'] and (key+'_'+name) in t:
                np.testing.assert_allclose(r[key+'_'+name],t[key+'_'+name],atol=.001)
    return r

def stats(q):
    out=[]
    previous=q.subset.isin(['previous','census'])
    subsets={'earlier':previous,'under4':previous&(q.G<4),'range':previous&(q.G>=2.81)&(q.G<3.81),
        'fresh':q.subset=='fresh','reserve':q.subset=='reserve','census':q.subset=='census','all':q.subset!='case'}
    for k in ('fresh','reserve'):
        subsets[k+'_1']=(q.subset==k)&(q.G<4.5)
        subsets[k+'_2']=(q.subset==k)&(q.G>=4.5)
    for name,indx in subsets.items():
        h=q[indx]
        if not len(h):continue
        for key in ['common','delta']:
            err={k:h[key].values-h[key+'_'+k].values for k in MODELS}
            for model,e in err.items():
                for base in ('zero','curve','line'):
                    if model==base:continue
                    old=abs(err[base]);new=abs(e);d=old-new
                    out.append(dict(sample=name,quantity=key,model=model,baseline=base,
                        old=np.median(old),new=np.median(new),improved=(d>0).sum(),bias=np.median(e),**central(d)))
    return pd.DataFrame(out)

def main():
    co=calibration()
    b=compare(load('test_predictions'),co)
    if '--train' in sys.argv:
        # Record coefficients and the sample-independent model before downloading
        # any outcomes into the comparison code.
        save('information_fit',co)
        r=stats(b)
    else:
        if (DATA/'information_fit.tsv').is_file():
            frozen=load('information_fit')
            pd.testing.assert_frame_equal(co,frozen,check_exact=False,atol=1.e-6,rtol=1.e-7)
        save('information_fit',co)
        new=compare(validation(),co)
        allpred=save('information_predictions',pd.concat([b,new],ignore_index=True))
        assert allpred.source_id.is_unique
        r=save('information_tests',stats(allpred))
    print(b[b.source_id==TAU].round(3).to_string(index=False))
    print(r.query('sample in ["range","fresh","reserve"] and baseline=="zero"').round(2).to_string(index=False))
    print(r.query('sample=="reserve" and baseline=="curve" and model=="information"').round(2).to_string(index=False))
if __name__=='__main__':main()
