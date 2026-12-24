"""Fit independent posterior chains. Never use pilot states for science."""
import os,shutil,time,json,hashlib,tempfile
from concurrent.futures import ProcessPoolExecutor
import argparse
import numpy as np
from setup_fit import make, FITS, OPTIONS, WORK, JD, OUTPUT, ROOT
from gravity import initialize
from sample import run
from refine import train, sample, Proposal
from report import summary,reconstruct
from diagnostics import elements

class JointProposal:
    # A t proposal for the independent CCD term. All 25 variables are sampled.
    # Widths approximate the within-transit diagnostic. Neither the diagnostic
    # nor any estimate from the pilot is ever used as a datum or a prior.
    def __init__(self,path,case):
        self.base=Proposal(path)
        self.shear=None
        assert self.base.shear is None
        self.rw=np.zeros((25,25))
        self.rw[:24,:24]=self.base.rw
        self.rw[24,24]=10.
        self.center=45. if case.endswith('robust') else 81.
        self.width=22. if case.endswith('robust') else 10.
        if case=='joint_gate4':self.center=69.
        if case in ('joint_fixed30','joint_fixed60'):self.center=86.
    def draw(self,rng,n):
        return np.c_[self.base.draw(rng,n),self.center+self.width*rng.standard_t(7,size=n)]
    def logq(self,x):
        return self.base.logq(x[:,:24])-4.*np.log1p(((x[:,24]-self.center)/self.width)**2/7.)
def pilot(arg):
    case,path,index=arg
    model=make(case)
    run(model,path,index,chunks=6,thin=20,initialize=initialize)
    return model.meta['matrix_sha256']
def production(arg):
    case,path,index,steps,offset=arg
    model=make(case)
    proposal=JointProposal(path/'proposal.npz',case) if model.fit_ccd else None
    sample(path,model,index,steps=steps,n=6,seed_offset=offset,proposal=proposal)
    return model.meta['matrix_sha256']
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def fit(case='main',workers=4,proposal=None,keep=14000,burn=2000,full=False,rep=0):
    if keep%20 or keep<1000:raise ValueError('invalid retained length')
    if OPTIONS[case].get('fit_ccd',False) and not proposal:raise ValueError('supply a 24-d pilot via --proposal')
    timer=time.monotonic()
    name=case if rep==0 else case+str(rep)
    folder=FITS/name
    folder.mkdir(parents=True,exist_ok=False)
    seed=int(hashlib.sha256(name.encode()).hexdigest()[:6],16)+160000
    boot=folder/'training'
    boot.mkdir()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        if proposal:
            path=FITS/proposal/'proposal.npz'
            if proposal=='previous':path=WORK/'dynamics/nosp/proposal.npz'
            shutil.copyfile(path,folder/'proposal.npz')
        else:
            hashes=list(pool.map(pilot,[(case,boot,i) for i in range(4)]))
            assert len(set(hashes))==1
            train(boot)
            shutil.copyfile(boot/'proposal.npz',folder/'proposal.npz')
        print('pilot complete',case,'elapsed',round(time.monotonic()-timer,2),flush=True)
        scores=list(pool.map(production,[(case,folder,i,burn+keep,seed) for i in range(4)]))
        assert len(set(scores))==1
    info=dict(case=case,keep=keep,burn=burn,n=24,seed=seed,rep=rep,proposal=proposal or 'own pilots',
              proposal_sha256=digest(folder/'proposal.npz'),matrix=scores[0],full=full)
    (folder/'run.json').write_text(json.dumps(info,indent=2)+'\n')
    summarize(folder)
    print(name,'complete in',round(time.monotonic()-timer,1),'seconds',flush=True)

def summarize(folder):
    info=json.loads((folder/'run.json').read_text())
    case=info['case'];full=info['full']
    m=make(case)
    if m.meta['matrix_sha256']!=info['matrix']:raise ValueError('changed data')
    p=[];lp=[];accept=[]
    for i in range(4):
        with np.load(folder/('production%d.npz'%i)) as a:
            p.append(a['p'][info['burn']:]);lp.append(a['lp'][info['burn']:]);accept.append(a['hits']/a['counts'])
    p=np.concatenate(p,axis=1).transpose(1,0,2);lp=np.concatenate(lp,axis=1).T
    assert lp.shape==(24,info['keep']) and p.shape==lp.shape+(25 if m.fit_ccd else 24,)
    rng=np.random.default_rng(info['seed']+80)
    recorded={}
    for chain in range(len(p)):
        idx=slice(None,None,1 if full else 20)
        d,linear=reconstruct(m,p[chain,idx],lp[chain,idx],m.meta['hip'],rng)
        if m.fit_ccd:d['J_CCD']=p[chain,idx,24]
        if full and (chain+1)%4==0:print(case,'reconstructed',chain+1,flush=True)
        for k,v in d.items():recorded.setdefault(k,[]).append(v)
    recorded={k:np.array(q) for k,q in recorded.items()}
    unthinned=recorded.copy() if full else elements(p,JD)
    if m.fit_ccd:unthinned['J_CCD']=p[:,:,24]
    if not m.meta['hip']:unthinned.pop('J_Hip',None)
    if m.fixed_gaia_mas is not None:
        recorded.pop('J_Gaia',None);unthinned.pop('J_Gaia',None)
    unthinned['log_marginal_posterior']=lp
    clean={k:summary(v) for k,v in unthinned.items()}
    print(case,'max Rhat',max(v['rhat'] for v in clean.values()),'min bulk',min(v['bulk'] for v in clean.values()),'min tail',min(v['tail'] for v in clean.values()),flush=True)
    for k in ('m_b','i_b','node_b','m_C','i_C','P_C','e_C','mutual','J_Gaia','J_CCD','J_Hip'):
        if k in clean:print(k,np.round(clean[k]['q'],4),round(clean[k]['rhat'],5),int(clean[k]['bulk']),flush=True)
    if full:
        vals=dict(unthinned)
        vals['chain']=np.broadcast_to(np.arange(len(p))[:,None],lp.shape)
        vals['step']=np.broadcast_to(np.arange(lp.shape[1])+info['burn'],lp.shape)
        if not all(np.all(np.isfinite(v)) for v in vals.values()):raise ValueError('nonfinite posterior')
        np.savez_compressed(folder/'full_posterior.npz',**vals)
    np.savez_compressed(folder/'joint_draws.npz',**{k:z[:,::20 if full else 1].ravel() for k,z in recorded.items()})
    np.savez_compressed(folder/'param_draws.npz',p=p[:,::20,:],lp=lp[:,::20])
    manifest=dict(sampling=info,input=m.meta,jd=JD,accept=np.array(accept).tolist(),diagnostics=clean,linear_fields=linear,
        probabilities=dict(retrograde=np.mean(unthinned['mutual']>90),C_lt90=np.mean(unthinned['i_C']<90),
        b_gt90=np.mean(unthinned['i_b']>90),b_gt13=np.mean(unthinned['m_b']>13)))
    (folder/'summary.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
    # Lossless per-chain compression. Keep the original until the file is checked.
    for i in range(4):
        path=folder/('production%d.npz'%i)
        alt=folder/('packed%d.npz'%i)
        with np.load(path) as d:
            np.savez_compressed(alt,**d)
            with np.load(alt) as z:
                for k in d.files:assert np.array_equal(d[k],z[k])
        alt.replace(path)
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case',choices=OPTIONS);cli.add_argument('--keep',type=int,default=14000)
    cli.add_argument('--burn',type=int,default=2000);cli.add_argument('--workers',type=int,default=4)
    cli.add_argument('--proposal');cli.add_argument('--rep',type=int,default=0);cli.add_argument('--full',action='store_true')
    cli.add_argument('--summary',action='store_true')
    args=vars(cli.parse_args())
    if args.pop('summary'):summarize(FITS/(args['case']+(str(args['rep']) if args['rep'] else '')))
    else:fit(**args)
