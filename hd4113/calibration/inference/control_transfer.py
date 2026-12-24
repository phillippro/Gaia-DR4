"""Transfer only *relative* excesses and gate offsets from field contrasts.

Reweight the gate 4 fits with the conditional likelihood of the 25 other
measurements. Censor variance differences at zero. The baseline CCD scatter
and the shared transit jitter are inferred for the target in all comparisons.
"""
import json
import numpy as np
from gate_compare import compute, blocks, ll, check, read, take, summarize, OUTPUT, CCD, logsumexp
from setup_fit import fitted
from gate_stars import OUT


def models(f):
    base,other,off=f['pooled']['excess_uas']
    delta=np.sqrt(max(other*other-base*base,0.))
    par=f['split']['excess_uas']
    noise=np.sqrt(np.maximum(0.,np.array(par[1:4])**2-par[0]**2))
    return {'calibrated':([delta]*3,[off]*3),
            'scatter_only':([delta]*3,[0.]*3),
            # A gate with no mixed transits has an unidentifiable offset.
            # Use only the scatter for the per-gate check.
            'by_gate':(noise.tolist(),[0.]*3),
            'restore':([0.]*3,[0.]*3)}


def run(case):
    prior=json.loads((OUT/'fit.json').read_text())
    orbit=case.replace('_gate4','')
    m=fitted(orbit)
    d=read(case)
    c=CCD();g=c.group[c.good];gate=c.gate[c.good]
    sel=np.isin(g,np.unique(g[gate!=4]))
    rows=m.rows[m.rows[:,1]==1][sel]
    assert np.array_equal(rows[:,4],g[sel]) and (gate[sel]!=4).sum()==25
    assert sorted(set(gate[sel]))==[4,7,8,9]
    p=np.searchsorted([4,7,8,9],gate[sel])
    r=np.vstack([compute(rows,m.meta,take(d,slice(i,i+600)))[1] for i in range(0,len(d['P_b']),600)])
    u,j=d['J_CCD']/1000.,d['J_Gaia']/1000.
    result={}
    for name,(s,bias) in models(prior).items():
        e=np.hypot(rows[:,3],np.r_[0.,s][p]/1000.)
        residual=r-np.r_[0.,bias][p]/1000.
        part=blocks(residual,g[sel],gate[sel],e,u,j)
        error=check(part,residual,g[sel],gate[sel],e,u,j)
        weight=ll(part,0.)
        if name=='restore':
            with np.load(OUTPUT/(orbit+'_gate_restore.npz')) as z:
                np.testing.assert_allclose(weight,z['logw'],rtol=0.,atol=1.e-8)
        x=summarize(d,weight)
        x['quad_check']=float(error)
        x['excess_uas']=s
        x['offset_uas']=bias
        x['jackknife_retro']=[]
        for i in range(4):
            keep=d['chain']//6!=i
            w=np.exp(weight[keep]-logsumexp(weight[keep]))
            x['jackknife_retro'].append(float(w@(d['mutual'][keep]>90)))
        result[name]=x
        np.savez_compressed(OUT/f'{orbit}_{name}.npz',chain=d['chain'],logw=weight)
        print(case,name,x['check']['ess'],x['m_b'][2],x['retro'],flush=True)
    (OUT/(orbit+'_transfer.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


def compare(variants=('calibrated','scatter_only','by_gate','restore'),filename='transfer_bf.json'):
    from sys import path
    from setup_fit import ROOT
    path.insert(0,str(ROOT/'coralie'))
    from evidence import ratio, groupweights, groupmean
    info={}
    with np.load(OUTPUT/'extended_gate4_bridge.npz') as z:
        g0=z['logratio_control'].reshape(4,-1)
        g1=z['logratio_reference'].reshape(4,-1)
    for name in variants:
        a0,w0=groupweights(OUT/f'extended_gaia0_{name}.npz')
        a1,w1=groupweights(OUT/f'extended_{name}.npz')
        assert a0.shape==g0.shape and a1.shape==g1.shape
        good=all(s['ess']>=400 and s['wmax']<=.025 and s['largest_chain']<=.22 for s in [w0,w1])
        r=dict(weight_full=w1,weight_control=w0,good_overlap=good)
        if good:
            def val(ids):
                return ratio(g0[ids],g1[ids])+groupmean(a1[ids])-groupmean(a0[ids])
            v=val(np.arange(4))
            leave=[val(np.arange(4)!=i) for i in range(4)]
            r.update(log_bf=v,bf=np.exp(v),jackknife_se=float(np.std(leave)*np.sqrt(3)),
                     group_log_bf=[val([i]) for i in range(4)])
        info[name]=r
        print(name,'good',good,'log ratio',r.get('log_bf'),flush=True)
    (OUT/filename).write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run('extended_gate4')
    run('extended_gate4_gaia0')
    compare()
