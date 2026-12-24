"""Production MCMC for variable-size RV inventories. Independent target-specific pilots."""
import argparse, json, time, hashlib, shutil
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from dataset import assemble, JD, WORK, velocity_groups, ROOT, RV_KEYS
from setup_fit import FITS, OPTIONS
from sample import run, wrap
from refine import sample, transform
from diagnostics import elements, load
from report import summary, solve_transposed, REFERENCE
from sample_joint import digest
INITIAL=dict(C98=9,C07=5.5,C14=4.9,MIKE=6,Keck1=5.5,Keck2=2,PFS1=1,PFS2=2.6,CORAVEL=7)
def initialize(m,rng,n,index):
    # Fixed, broad pilot cloud. Used solely to fit proposals, never to form priors.
    ref=np.array([526.64,-.4,.9005,-.80,93,.65,-.13,31.14,.674,10.8,.88,-.123,-.704,57.6,1.05,
                  *[INITIAL[k] for k in m.meta['rv_keys']],1.4,14.,81.])
    scale=np.r_[.09,.5,.005,.03,3,.36,.63,.025,.0003,1.,.042,.034,.065,1.6,.079,
                np.maximum(ref[15:-3]*.3,.5),.77,8.,14.]
    if m.rv_gp:
        ref=np.r_[ref,2.,np.log(12.)]
        scale=np.r_[scale,1.,1.6]
    if m.rv_df is not None:
        ref=np.r_[ref,np.zeros(m.nr)]
        scale=np.r_[scale,np.ones(m.nr)]
    assert len(ref)==18+m.nr+2*m.rv_gp+m.nr*(m.rv_df is not None)
    x=wrap(ref+rng.normal(size=(n,len(ref)))*scale)
    x[:,5]=rng.uniform(-.94,.94,n)
    x[:n//5,6]+=np.pi
    x[:n//6,11]*=-1
    x[:,9]+=(index-1.5)*.4
    x=wrap(x)
    if m.rv_df is not None:x[:,-m.nr:]=rng.normal(size=(n,m.nr))
    for k in range(100):
        bad=~np.isfinite(m(x))
        if not bad.any():return x
        x[bad]=wrap(ref+rng.normal(size=(bad.sum(),len(ref)))*scale*.4)
    raise ValueError('Could not initialize')
def getmod(info):
    m=assemble(info['source'],info['case'],**info.get('options',{}))
    assert m.meta['matrix_sha256']==info['matrix'] and m.meta['rv_keys']==info['rv_keys']
    return m
def pilot(arg):
    info,d,i=arg
    m=getmod(info)
    run(m,d/'training',i,n=48,chunks=info['chunks'],size=1000,thin=10,initialize=initialize)
    return m.meta['matrix_sha256']
def start(name,source='extended',case='joint',workers=4,keep=18000,burn=3000,chunks=5,full=False,proposal=None,**options):
    assert keep%20==0 and keep>=1000 and chunks>=3 and burn>=0
    d=FITS/name
    m=assemble(source,case,**options)
    info=dict(name=name,source=source,case=case,options=options,keep=keep,burn=burn,n=24,
              seed=int(hashlib.sha256(name.encode()).hexdigest()[:6],16)+33804,chunks=chunks,full=full,
              proposal=proposal or 'own pilots',matrix=m.meta['matrix_sha256'],rv_keys=m.meta['rv_keys'])
    if not d.exists():
        d.mkdir(parents=True)
        (d/'training').mkdir()
        (d/'config.json').write_text(json.dumps(info,indent=2)+'\n')
        (d/'inputs.json').write_text(json.dumps(m.meta,indent=2)+'\n')
    else:
        assert info==json.loads((d/'config.json').read_text()),'Incompatible resume'
    print(name,m.meta['n_rv'],m.meta['n_gaia'],m.meta['n_hip'],m.meta['labels'],flush=True)
    if not (d/'proposal.npz').exists():
        assert not list(d.glob('production*.npz'))
        if proposal:
            assert json.loads((FITS/proposal/'config.json').read_text())['rv_keys']==info['rv_keys']
            shutil.copyfile(FITS/proposal/'proposal.npz',d/'proposal.npz')
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                h=list(pool.map(pilot,[(info,d,i) for i in range(4)]))
                assert len(set(h))==1
    return info


def train(d,info):
    from sklearn.mixture import GaussianMixture
    n=info['chunks']
    p,lp,rates=load(d/'training',n//2,n)
    x=p.reshape(-1,p.shape[-1])
    print('pilot rates',rates,'scores',np.median(lp,axis=(1,2)),flush=True)
    rng=np.random.default_rng(info['seed']+55)
    x=x[rng.choice(len(x),size=min(len(x),30000),replace=False)]
    soft=np.r_[np.ones(x.shape[1]-18),1.5,20.,30.]
    if info['case']=='joint_gp':
        soft=np.r_[np.ones(len(info['rv_keys'])),1.5,20.,30.,2.,3.]
    if info['case'].startswith('joint_rvt'):
        k=len(info['rv_keys'])
        soft=np.r_[np.ones(k),1.5,20.,30.,np.full(k,np.inf)]
    t=transform(x,soft)
    models=dict(soft=soft,rw=np.linalg.cholesky(np.cov(x.T)))
    for j,a in enumerate([t[:,:15],t[:,15:]]):
        loc=a.mean(axis=0)
        L=np.linalg.cholesky(np.cov(a.T))
        y=np.linalg.solve(L,(a-loc).T).T
        g=GaussianMixture(n_components=(12,3)[j],max_iter=150,tol=2e-3,
                          reg_covar=1.e-4,random_state=info['seed']+j).fit(y)
        print('proposal',j,'iterations',g.n_iter_,'converged',g.converged_,flush=True)
        models[f'm{j}']=loc+g.means_@L.T
        models[f'L{j}']=L@np.linalg.cholesky(g.covariances_)*.97
        models[f'w{j}']=g.weights_
    np.savez(d/'new.npz',**models)
    (d/'new.npz').replace(d/'proposal.npz')

def values(p,m):
    if p.shape[-1]!=m.nr+18+2*m.rv_gp+m.nr*(m.rv_df is not None):raise ValueError('dimension mismatch')
    # elements() includes the old fixed-length noise vector. Discard and
    # regenerate all noise entries so no group can inherit another's scale.
    a=p if p.shape[-1]>=24 else np.pad(p,[(0,0)]*(p.ndim-1)+[(0,24-p.shape[-1])])
    el={k:v for k,v in elements(a,m.state_jd).items() if not k.startswith('J_')}
    for j,k in enumerate(m.meta['rv_keys']+['Hip','Gaia','CCD']):
        if k=='Hip' and not m.meta['hip']:continue
        if k=='Gaia' and m.meta.get('options',{}).get('fixed') is not None:continue
        el['J_'+k]=p[...,15+j]
    if m.rv_gp:
        el['rv_gp_mps']=p[...,-2]
        el['rv_tau_d']=np.exp(p[...,-1])
    if m.rv_df is not None:
        for j,k in enumerate(m.meta['rv_keys']):el['z_'+k]=p[...,-m.nr+j]
    return el
def reconstruct(m,p,lp,rng):
    n=len(p)
    score,extra=m(p,True)
    np.testing.assert_allclose(score,lp,rtol=0,atol=1.e-7)
    el=values(p,m)
    for j,k in enumerate(['m_b','P_C','e_C','i_C','node_C','a_C']):
        b=extra[:,j]
        if k=='i_C':b=np.rad2deg(np.arccos(b))
        if k=='node_C':b=np.rad2deg(b)%360
        np.testing.assert_allclose(b,el[k],atol=1.e-7,rtol=1.e-9)
    L=extra[:,35:156].reshape(-1,11,11)
    beta=solve_transposed(L,extra[:,24:35]+rng.normal(size=(n,11)))
    beta[:,:4]+=REFERENCE[:4]
    if m.rv_gp:
        offset_L=extra[:,159+m.nr:].reshape(-1,m.nr,m.nr)
        offsets=solve_transposed(offset_L,extra[:,159:159+m.nr]+rng.normal(size=(n,m.nr)))
    elif m.rv_df is not None:
        offsets=extra[:,159:159+m.nr]
        assert not np.any(extra[:,159+m.nr:])
    else:
        offsets=extra[:,159:159+m.nr]+rng.normal(size=(n,m.nr))*extra[:,159+m.nr:]
    names=['east','north','pmra','pmdec','parallax','colour','frame_E','frame_N','frame_pmE','frame_pmN','frame_plx']
    if not m.meta['hip']:names=names[:6]
    el.update(dict(zip(names,beta.T)))
    names_rv=['offset_'+k for k in m.meta['n_rv']]
    el.update(dict(zip(names_rv,offsets.T)))
    el['node_b_360']=el['node_b']%360
    return el,names+names_rv

def production(arg):
    d,info,i=arg
    m=getmod(info)
    path=d/f'production{i}.npz'
    # Independent RNG streams. A given proposal-type schedule is shared by six
    # independent states in one batch. No states are exchanged after training.
    if not path.exists():
        sample(d,m,i,steps=info['burn']+info['keep'],n=6,seed_offset=info['seed'])
    p,lp,accept=trace(path,info)
    idx=slice(None,None,1 if info['full'] else 20)
    restore=d/f'conditional{i}.npz'
    if not restore.exists():
        results={}
        for j in range(len(p)):
            rng=np.random.default_rng(info['seed']+3700+i*6+j)
            item,names=reconstruct(m,p[j,idx],lp[j,idx],rng)
            for k,v in item.items():results.setdefault(k,[]).append(v)
            if info['full']:print(i,'conditional',j+1,flush=True)
        np.savez(d/f'conditional{i}.tmp.npz',linear=np.array(names),**results)
        (d/f'conditional{i}.tmp.npz').replace(restore)
    return m.meta['matrix_sha256']

def trace(path,info):
    with np.load(path) as a:
        p=a['p'][info['burn']:].transpose(1,0,2)
        lp=a['lp'][info['burn']:].T
        accept=a['hits']/a['counts']
    nr=len(info['rv_keys'])
    assert p.shape==(6,info['keep'],18+nr+2*(info['case']=='joint_gp')+nr*info['case'].startswith('joint_rvt')) and lp.shape==p.shape[:2]
    assert np.isfinite(p).all() and np.isfinite(lp).all()
    return p,lp,accept
def pack(d):
    for i in range(4):
        path=d/f'production{i}.npz'
        temp=d/f'packed{i}.npz'
        with np.load(path) as a:
            np.savez_compressed(temp,**a)
            with np.load(temp) as b:
                for k in a.files:assert np.array_equal(a[k],b[k])
        temp.replace(path)
def summarize(d,info):
    m=getmod(info)
    items=[trace(d/f'production{i}.npz',info) for i in range(4)]
    p,lp,accept=[np.concatenate(v) if h<2 else np.array(v) for h,v in enumerate(zip(*items))]
    del items
    restored={}
    for i in range(4):
        with np.load(d/f'conditional{i}.npz') as z:
            linear=z['linear'].tolist()
            for k in z.files:
                if k!='linear':restored.setdefault(k,[]).append(z[k])
    for k,z in restored.items():restored[k]=np.concatenate(z)
    target=restored.copy() if info['full'] else values(p,m)
    target['logposterior']=lp
    for k,v in target.items():assert v.shape==lp.shape and np.isfinite(v).all(),k
    clean={k:summary(v) for k,v in target.items() if k!='node_b_360'}
    flags={'retrograde':target['mutual']>90,'C_lt90':target['i_C']<90,
           'b_gt90':target['i_b']>90,'b_gt13':target['m_b']>13}
    from report import neff
    prob={k:float(v.mean()) for k,v in flags.items()}
    mc={k:(float(neff(v.astype(float))) if v.min()!=v.max() else None) for k,v in flags.items()}
    print(info['name'],'max Rhat',max(v['rhat'] for v in clean.values()),'min bulk',min(v['bulk'] for v in clean.values()),
            'min tail',min(v['tail'] for v in clean.values()),'retro',prob['retrograde'],flush=True)
    for k in ('P_b','e_b','K_b','m_b','i_b','node_b','m_C','i_C','P_C','e_C','mutual','J_Gaia','J_CCD','J_Hip'):
        if k in clean:print(k,np.round(clean[k]['q'],4),round(clean[k]['rhat'],5),int(clean[k]['bulk']),flush=True)
    np.savez_compressed(d/'joint_draws.npz',**{k:z[:,::20 if info['full'] else 1].ravel() for k,z in restored.items()})
    np.savez_compressed(d/'param_draws.npz',p=p[:,::20,:],lp=lp[:,::20])
    if info['full']:
        np.savez_compressed(d/'full_posterior.npz',**target,
            chain=np.broadcast_to(np.arange(24)[:,None],lp.shape),
            step=np.broadcast_to(np.arange(info['keep'])+info['burn'],lp.shape))
    manifest=dict(sampling=info,input=m.meta,jd=JD,accept=accept.tolist(),diagnostics=clean,
                  linear_fields=linear,probabilities=prob,indicator_ess=mc)
    (d/'summary.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
    pack(d)
    # Verify every retained conditional draw before dropping scratch files.
    with np.load(d/('full_posterior.npz' if info['full'] else 'joint_draws.npz')) as z:
        for k,y in restored.items():assert np.array_equal(z[k].reshape(y.shape),y)
    for i in range(4):(d/f'conditional{i}.npz').unlink()
    (d/'complete').write_text(digest(d/'summary.json')+'\n')
def finish(name,workers=4):
    tic=time.monotonic()
    d=FITS/name
    if (d/'complete').exists():
        assert (d/'complete').read_text().strip()==digest(d/'summary.json')
        print(name,'already complete')
        return
    info=json.loads((d/'config.json').read_text())
    if not (d/'proposal.npz').exists():
        assert not list(d.glob('production*.npz'))
        train(d,info)
    info['proposal_sha256']=digest(d/'proposal.npz')
    info['pilot']=info['proposal']
    info['case_model']=info['case']
    if (d/'run.json').exists():assert info==json.loads((d/'run.json').read_text())
    (d/'run.json').write_text(json.dumps(info,indent=2)+'\n')
    with ProcessPoolExecutor(max_workers=workers) as pool:
        h=list(pool.map(production,[(d,info,i) for i in range(4)]))
        assert len(set(h))==1
    summarize(d,info)
    print(name,'complete in',round(time.monotonic()-tic,1),'production seconds',flush=True)
if __name__=='__main__':
    from train import arguments
    args=arguments()
    start(**args)
    finish(args['name'],args['workers'])
