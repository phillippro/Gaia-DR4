"""Input and algebra checks, including the variable number of zero points and jitters."""
from sampling import *
from dataset import records,dace,OUT,Time
from archive_headers import records as tap
from check_fit import predict
from setup_fit import make
from joint import load_rv
from model import ROOT as DATA
import csv
def audit():
    rows=records()
    box=list(csv.DictReader((OUT/'box.csv').open()))
    assert set(r['dp_id'] for r in box)==set(r['dp_id'] for r in rows)
    groups=['CORALIE98','CORALIE07','CORALIE14']
    assert [sum(x['era']==k and x['ok'] for x in rows) for k in groups]==[119,93,230]
    dates=np.array([float(x['BJD_TDB']) for x in rows])
    obs=Time([x['date_obs'] for x in rows],format='isot',scale='utc')
    offset=(dates-obs.tdb.jd)*86400.-.5*np.array([float(x['exptime']) for x in rows])
    assert np.all(abs(offset)<800.) and np.all(np.diff(dates)>0)
    result=dict(n_raw=len(rows),n_eligible=sum(x['ok'] for x in rows),box_and_by_name_identical=True,
                bjd_minus_midtdb_sec=np.percentile(offset,[0,50,100]).tolist(),comparisons={})
    for src,rr in [('DACE',dace()),('legacy',load_rv(DATA)[0])]:
        for key,r in rr.items():
            if not key.startswith('COR'):continue
            if key=='CORAVEL':continue
            delta=abs(dates[None,:]-r[:,None,0])
            ix=delta.argmin(axis=1)
            dt=delta.min(axis=1)
            paired=dt<.015
            item=dict(n=len(r),within_21min=int(paired.sum()),unique_matches=len(set(ix[paired])),
                 unpaired_bjd=r[~paired,0].tolist(),failed_qc=sum(not rows[i]['ok'] for i in ix[paired]))
            if paired.any():
                residual=np.array([rows[i]['values'] for i in ix[paired]])-r[paired]
                item.update(median_offset=np.median(residual,axis=0).tolist(),
                    maxabs_residual=np.max(abs(residual-np.median(residual,axis=0)),axis=0).tolist())
            result['comparisons'][src+'_'+key]=item
    print('archive check',result,flush=True)
    for s,n in [('extended',533),('public',459),('nightly',482)]:
        rv=velocity_groups(s)[0]
        assert sum(map(len,rv.values()))==n,(s,sum(map(len,rv.values())))
        if s=='public':assert not any(k.startswith(('MIKE','PFS')) for k in rv)
    return result

def check():
    result=audit()
    rng=np.random.default_rng(773)
    # Equality to the original seven offsets using the same selection.
    with np.load(FITS/'joint'/'param_draws.npz') as f:x=f['p'][:10,0]
    original=make('joint')
    score,a=original(x,True)
    rv=load_rv(DATA)
    other=make('joint',rv_input=rv)
    assert other.nr==7
    alt,b=other(x,True)
    np.testing.assert_allclose(alt,score,atol=1.e-8,rtol=0)
    np.testing.assert_allclose(b[:,159:],a[:,10:24],rtol=0,atol=1.e-10)
    result['legacy7_max_delta_logp']=float(max(abs(score-alt)))
    for src in ['public','extended','coralie','coravel','nightly']:
        m=assemble(src);pts=initialize(m,rng,8,0)
        pts[:,:15]=x[:8,:15]
        lp,a=m(pts,True)
        assert np.isfinite(lp).all()
        d,names=reconstruct(m,pts,lp,rng)
        assert len(names)==m.nr+11
        for j,k in enumerate(m.meta['rv_keys']):
            assert np.array_equal(d['J_'+k],pts[:,15+j])
            bad=pts.copy();bad[:,15+j]=-1.
            assert not np.isfinite(m(bad)).any()
        errs=[]
        for p,r in zip(pts[:3],a):
            st,off,beta,cov=predict(m,p)
            L=r[35:156].reshape(11,11)
            b=np.linalg.solve(L.T,r[24:35])
            np.testing.assert_allclose(st,r[6:9],atol=2.e-5,rtol=1.e-8)
            np.testing.assert_allclose(off,r[159:159+m.nr],atol=1.e-5)
            np.testing.assert_allclose(b,beta,atol=1.e-5,rtol=1.e-8)
            np.testing.assert_allclose(np.linalg.inv(L@L.T),cov,atol=1.e-7,rtol=1.e-7)
            errs.append([*abs(st-r[6:9]),max(abs(off-r[159:159+m.nr])),max(abs(b-beta))])
        result[src]=dict(n_rv=m.meta['n_rv'],max_dense_errors=np.max(errs,axis=0).tolist())
        print(src,result[src],flush=True)
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':check()
