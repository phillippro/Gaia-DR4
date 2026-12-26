"""Optional re-extraction of the 80 matched epoch fits. Requires the original local cache."""
from study import *
from target_checks import motion
import argparse

def prepare(lb):
    prev=lb/'results'
    data=lb/'work'
    folder=lb.parent/'validation/work/bright'
    hashes={}
    def check(f):
        x=digest(f)
        hashes[str(f.relative_to(lb.parent))]=x
        return f
    a=read(check(prev/'comparison_stars.tsv'))
    matched=a[(a.status=='ok')&(a.subset=='matched')].copy()
    assert len(matched)==80
    hip=pd.concat([pd.read_csv(check(f)) for f in sorted(data.glob('h2s*.csv'))])
    g=pd.read_csv(check(data/'controls.csv'),dtype={'source_id':str})
    h=hip.set_index('hip').to_dict('index')
    v=g.set_index('source_id').to_dict('index')
    p=original()
    ref={s.sid:s for s in p.stars}
    items=[]
    terms=[]
    constants=[]
    for r in matched.itertuples():
        sid=r.source_id
        s=ref[sid]
        assert r.hip==s.hip
        raw=check(folder/(sid+'.csv'))
        assert digest(raw)==meta('metadata',ROOT/'training/inputs')['epoch_sha256'][sid]
        h0=motion.hip2(h[r.hip])
        g0=motion.gaia(v[sid])
        x=Epochs(raw,sid,plx=g0.v[2],rv=r.rv)
        assert list(s.a.transit_id)==list(x.ids)
        assert np.max(np.abs(x.d.ra0.values-g0.v[0]))<1.e-8 and np.max(np.abs(x.d.dec0.values-g0.v[1]))<1.e-8
        d=motion.residual(h0.v,g0.v,26.25,r.rv)
        close([r.g_e,r.g_n],d[2:4],1e-7)
        b,_,_,y=x.reduce()
        row=dict(source_id=sid,hip_id=r.hip,rv=r.rv,rv_source=r.rv_source,
                 split=s.st.split,G=r.G,color=r.color,ruwe=r.ruwe)
        for label,pos in [('hip',h0.v),('gaia',g0.v)]:
            for k,w in zip(motion.KEYS,pos):row[label+'_'+k]=w
        for m in METHODS:
            z=b+np.linalg.lstsq(x.h,y[m],rcond=None)[0]
            for k,w in zip(BASIS,z):row[m+'_'+k]=w
        items.append(row)
        # Keep the columns needed to apply the correction, in mas per microarcsecond.
        covariates=np.c_[np.ones((s.st.n,1))*s.H,s.Z]
        jac=np.linalg.lstsq(x.h,covariates,rcond=None)[0]*.001
        close(x.h.T@(x.h@jac-.001*covariates),0.,1.e-8)
        # Independently check a refit, using the all-training model for this numerical identity only.
        mod=coefs(0,'visits')[0]
        dx=(b+np.linalg.lstsq(x.h,y['median']-s.corr(mod)*.001,rcond=None)[0])
        close(dx,np.array([row['median_'+k] for k in BASIS])-jac@mod,1.e-7)
        for k,z in zip(BASIS,jac):
            terms.append(dict(source_id=sid,parameter=k,**dict(zip(HKEYS+ZKEYS,z))))
    store_table('field_map',terms,I)
    store_table('field_stars',items,I)
    f=read(check(prev/'frame.tsv'))
    store_table('catalogue_rotations',f[f['case']=='preferred'],I)
    dump('field_hashes',hashes,I)
    print('Matched stars:',len(items),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('long_baseline',type=Path)
    prepare(parser.parse_args().long_baseline.resolve())
