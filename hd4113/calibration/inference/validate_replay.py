"""Check the offline public-input reproduction against the archived chains."""
import hashlib, json, platform, sys, subprocess
from pathlib import Path
import numpy as np
import scipy
from manuscript import OUT,PAPER,chain,load,diagnostics

BASE=OUT/'samples'/'public_esa'
REDO=OUT/'public_replay'
PORTABLE=PAPER/'public_fit'


def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()

def compare(first,second,omit=()):
    result={}
    with np.load(first,allow_pickle=False) as a,np.load(second,allow_pickle=False) as b:
        keep=set(a.files)-set(omit)
        assert keep==set(b.files),(keep-set(b.files),set(b.files)-keep)
        for k in sorted(keep):
            v,w=a[k],b[k]
            assert v.shape==w.shape
            result[k]=dict(shape=list(v.shape),equal=bool(np.array_equal(v,w)),
                         max_absolute_error=float(np.max(np.abs(v.astype(float)-w.astype(float)))))
    return result


def verify(traces=False):
    saved=chain('public_esa')
    d=diagnostics(saved)
    cfg=load(REDO/'config.json')
    assert cfg==load(BASE/'config.json')==load(PORTABLE/'config.json')
    stamp=saved['sampling']['proposal_sha256']
    assert len({digest(folder/'proposal.npz') for folder in (BASE,REDO,PORTABLE)}|{stamp})==1
    runs=[compare(BASE/f'production{i}.npz',REDO/f'production{i}.npz') for i in range(4)]
    same=all(z['equal'] for run in runs for z in run.values())
    print('Production arrays identical',same,runs[0],flush=True)
    if traces:return
    state=compare(BASE/'full_posterior.npz',REDO/'posterior.npz',['chain','step'])
    n=len(state)
    equal=sum(q['equal'] for q in state.values())
    print('Joint posterior',equal,'of',n,flush=True)
    print({k:v['max_absolute_error'] for k,v in state.items() if not v['equal']},flush=True)
    again=load(REDO/'result.json')
    assert set(saved['diagnostics'])==set(again['diagnostics'])
    assert all(x['shape']==[24,16000] for x in state.values())
    assert again['retrograde']==d['prob_retro']
    assert same and equal==n
    for k in saved['diagnostics']:
        np.testing.assert_array_equal(saved['diagnostics'][k]['q'],again['diagnostics'][k]['q'])
    report=dict(model='public_esa',method='Same seeds, fixed proposal, standalone offline replay',
           n_chain=24,n_retained=384000,n_joint_fields=n,production_identical=same,
           retained_fields_identical=equal,summary=d,field_names=sorted(state),matrix_sha256=cfg['matrix'],
           proposal_sha256=stamp,python=platform.python_version(),numpy=np.__version__,
           scipy=scipy.__version__,platform=platform.system(),machine=platform.machine(),
           portable_sha256={k:digest(PORTABLE/k) for k in ('run.py','engine.py','likelihood.cpp','rv_noise.hpp')})
    (PORTABLE/'replay_check.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('Replay verified',d,flush=True)

if __name__=='__main__':verify('--traces' in sys.argv)
