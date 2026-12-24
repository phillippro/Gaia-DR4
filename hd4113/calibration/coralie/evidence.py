"""Matched Gaia reflex controls under alternative noise distributions.
Natural logarithms and four group jackknife errors throughout. Never compare
normalizations across data selections with non-cancelling flat offset priors.
"""
import json
import numpy as np
from scipy.special import logsumexp
from dataset import OUTPUT
from bridge import ratio


def groupmean(logw):
    return logsumexp(logw)-np.log(logw.size)


def groupweights(filename):
    with np.load(OUTPUT/filename) as z:
        v=z['logw']
        if 'chain' in z.files:
            np.testing.assert_array_equal(z['chain'],np.repeat(np.arange(24),len(v)//24))
    w=np.exp(v-logsumexp(v))
    return v.reshape(4,-1),dict(n=len(v),ess=1./(w@w),wmax=w.max(),
                                largest_chain=w.reshape(24,-1).sum(1).max())


def evidence(case, variant=None):
    base=case.removesuffix('_gate4')
    path=OUTPUT/f'{case}_bridge.npz'
    with np.load(path) as a:
        d0=a['logratio_control'].reshape(4,-1)
        d1=a['logratio_reference'].reshape(4,-1)
    ids=np.arange(4)
    result=dict(case=case,noise=variant or 'fitted')
    if variant:
        suffix='_gate_extra' if case.endswith('gate4') else '_weights_'+variant
        a0,w0=groupweights(base+'_gaia0'+suffix+'.npz')
        a1,w1=groupweights(base+suffix+'.npz')
        result.update(weight_full=w1,weight_control=w0)
        assert a0.shape==d0.shape and a1.shape==d1.shape
        result['good_overlap']=all(w['ess']>=400. and w['wmax']<.025 and w['largest_chain']<.22 for w in [w0,w1])
    else:
        result['good_overlap']=True
        a0=a1=np.zeros((4,1))
    def estimate(take):
        return ratio(d0[take],d1[take])+groupmean(a1[take])-groupmean(a0[take])
    r=estimate(ids)
    leave=[estimate(ids[ids!=i]) for i in ids]
    groups=[estimate(np.array([i])) for i in ids]
    result.update(log_bf=r,bf=np.exp(r),group_log_bf=groups,
        delta_full=groupmean(a1),delta_control=groupmean(a0),jackknife_se=float(np.std(leave)*np.sqrt(3.)))
    print(case,variant,round(r,4),round(np.exp(r),2),round(result['jackknife_se'],4),result['good_overlap'],flush=True)
    return result


def calculate():
    report={}
    for case in ['extended','extended_gate4','extended_fixed60','extended_field']:
        if not (OUTPUT/(case+'_bridge.npz')).exists():continue
        report[case]=evidence(case)
        if case=='extended_gate4' and (OUTPUT/'extended_gaia0_gate_extra.npz').exists():
            report['gate_noise']=evidence(case,'gate_noise')
        if case!='extended':continue
        for noise in ['formal_gaussian','t6','t4','t10','hip_orbit_1','hip_orbit_2','rv_t6','rv_t10']:
            path=OUTPUT/('extended_gaia0_weights_'+noise+'.npz')
            if path.is_file() and (OUTPUT/f'extended_weights_{noise}.npz').exists():
                report[noise]=evidence(case,noise)
    (OUTPUT/'reflex_evidence.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    calculate()
