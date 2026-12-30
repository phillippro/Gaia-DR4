"""Re-evaluate Gl 229 using the independent, normalized A insertions.
All proposal multipliers are removed. The no-A distribution is unchanged.
The absolute no-A normalizer can be kept or conditioned out in summaries.
"""
import refit_pair as rp
import renew_wide as rw
from refit_pair import np,logsumexp,patch,os,sys
from contextlib import contextmanager
import time
store=rw.store
def path(r,key):
    return store/f'pool_{key}_{r}.npz'
def assemble(r,inputs,key):
    rows=[]
    for name,ali in inputs:
        assert name in ['tilt','raw']
        with np.load(rw.path(r,ali,name)) as f:
            now={k:f[k]for k in f.files}
        assert abs(now['z']-now['src']-now['logchange'])<1.e-8
        if rows:
            assert now['src']==rows[-1]['src'] and now['scale']==rows[-1]['scale']
            np.testing.assert_array_equal(now['chart'],rows[-1]['chart'])
        rows.append(now)
    return combine(r,rows,key)
def combine(r,rows,key):
    t=time.time();n=len(rows)
    assert len(set(int(x['seed'])for x in rows))==n
    rawz=np.array([v['z'] for v in rows])
    propz=np.array([v['z']-v['g'] for v in rows])
    z=logsumexp(rawz)-np.log(n);g=z-(logsumexp(propz)-np.log(n))
    y=rw.normalized(rawz)
    def cat(k):return np.concatenate([v[k] for v in rows])
    raw=np.concatenate([v['raw']*p for p,v in zip(y,rows)])
    prop=np.concatenate([v['prop']*p for p,v in zip(rw.normalized(propz),rows)])
    for d in (raw,prop):np.testing.assert_allclose(d.sum(),1.,atol=1.e-11)
    x,M,U,par=map(cat,['x','meta','u','parent']);chart=rows[0]['chart'];scale=rows[0]['scale']
    np.testing.assert_allclose(np.exp(-rw.gt.tilt(M[:,5])-g)*prop,raw,atol=1.e-14,rtol=2.e-10)
    pre=rw.true(0,r)[4]
    assert abs(pre-rows[0]['src'])<1.e-7
    P=rw.Model(rw.K)
    base=rw.Anchors(P,'A',scale,'c_none_main',chart)
    ix=np.random.default_rng(774813+r).choice(len(x),min(3500,len(x)),replace=False)
    L,F=base.batch(U[ix],True)
    assert np.isfinite(L).all()
    _,truth=P.batch(F,'A')
    err=np.max(abs(F-x[ix]))
    assert err<2.e-6
    np.testing.assert_allclose(M[ix,:],truth,atol=2.e-5,rtol=1.e-8)
    a=np.bincount(par,weights=raw)
    k=dict(key=key,rep=r,groups=n,draws=len(x),renew=z-pre,baseZ=z,prior=pre,g=g,
      maxshare=max(y),low=min(rawz)-pre,high=max(rawz)-pre,range=np.ptp(rawz),raw_ess=rw.dr.ess(raw),tilt_ess=rw.dr.ess(prop),
      parent_ess=rw.dr.ess(a),peak=max(a),err=err,seconds=time.time()-t)
    for nom,v in [('raw',raw),('tilt',prop)]:
        k[nom+'_below70']=v@(M[:,5]<70.)
        for s,val in zip(('05','16','50','84','95'),rw.dr.quant(M[:,5],v,[.05,.16,.5,.84,.95])):k[nom+s]=val
    store.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(path(r,key),x=x,meta=M,u=U,parent=par,z=z,g=g,raw=raw,prop=prop,scale=scale,chart=chart)
    rw.dr.write('gl_pool_'+key+'_'+str(r),[k])
    print('verified',k,flush=True)
@contextmanager
def replace(r,key):
    file=path(r,key)
    with np.load(file) as d:
        meta=dict(scale=float(d['scale']),preset='c_none_main')
        restored=(d['x'],d['meta'],d['raw'],d['prop'],float(d['z']),float(d['g']))
    def recover(j,rep):
        assert j==1 and rep==r
        return restored
    def listing(k,j,folders):
        assert k==rw.K and j==1 and folders==[rw.gt.folder(r)]
        yield file,meta
    with patch.object(rp.a.gt,'recover',recover),patch.object(rp.bp.dy,'list_results',listing):
        yield
def test(r,n):
    # This uses an actual reduced calibration path under a separate name.
    tic=time.time()
    # Avoid overwriting any in-progress path.
    p=store/f'check_{r}.npz'
    with patch.object(rw,'path',lambda *args:p):
        # Separate test outputs must not match gl_renew file masks.
        write=rw.dr.write
        with patch.object(rw.dr,'write',lambda lab,v:write('small_'+lab,v)):
            rw.run(r,n,8,'tilt',0,False)
        assemble(r,[('tilt',0)],'small')
    with replace(r,'small'):
        rp.osmc.smc(1,r,0,n,8,'small10')
        print('outer checked',time.time()-tic,flush=True)
def main():
    task=sys.argv[1];i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    if task=='test':return test(i,int(sys.argv[2]))
    if task=='mix':
        key,branches,ids=sys.argv[2:5]
        return assemble(i,[(a,int(b)) for a in branches.split(',') for b in ids.split(',')],key)
    stage,key,n,moves,runs,it,tag=sys.argv[1:8]
    n,moves,runs,it=map(int,[n,moves,runs,it])
    if stage=='first':
        r,run=divmod(i,runs)
        with replace(r,key):rp.osmc.smc(1,r,run,n,moves,tag)
    elif stage=='both' or stage in ['null','gap','triple']:
        pairs=['null','gap'] if stage=='both' else [stage]
        r,j=divmod(i,len(pairs))
        what=pairs[j]
        with replace(r,key):
            rp.draw(what,1,r,it,n,runs,tag)
            rp.summarize(what,1,r,it)
    else:raise ValueError(stage)
if __name__=='__main__':main()
