"""Importance trials for the DR1 fit. Low-overlap cases require separate chains."""
import argparse,json
from dataset import assemble,records,OUT,OUTPUT,JD
from sampling import values,FITS
from sensitivity import unthinned,summarize
from setup_fit import OPTIONS
import numpy as np
from scipy.special import logsumexp
PRIORS=['star_0.976_0.049','star_1.05_0.04','star_1.0_0.12','flat_i','uniform_mC','uniform_PC','thermal_C',
        'sigma_white_50','sigma_white_200','sigma_shared_25','sigma_shared_100']
CASES=['kj','k1','early','local','rawhip','hip2','hip5','no_floor','gravity_wide','north_wide',
       'imaging_wide','no2016','grav1','grav2','gate4','thin','period','robust','fixed30','fixed60']
SOURCES=['nightly','trim','allflags','no_recent']
def describe(d,lw):
    q=summarize(d,lw)
    c=q['check']
    c['weak_overlap']=bool(c['ess']<400 or c['max_weight']>.025 or c['max_chain']>.22)
    ind=(d['mutual']>90).reshape(24,-1)
    rat=lw.reshape(24,-1)
    q['block_retro']=[float(np.sum(np.exp(rat[i*6:(i+1)*6]-logsumexp(rat[i*6:(i+1)*6]))*ind[i*6:(i+1)*6])) for i in range(4)]
    q['block_range']=np.ptp(q['block_retro'])
    return q
def show(case,q):
    print(case,'ESS %.0f max=%.4f mb=%.3f i=%.2f mC=%.2f iC=%.2f retro=%.4f range=%.3f'%(
        q['check']['ess'],q['check']['max_weight'],q['m_b'][2],q['i_b'][2],q['m_C'][2],q['i_C'][2],
        q['retro'],q['block_range']),flush=True)
def run(base='extended',suite='screen',stride=20,size=48):
    info=json.loads((FITS/base/'config.json').read_text())
    ref=assemble(info['source'],info['case'])
    p,lp=unthinned(base,stride)
    p=p.reshape(-1,p.shape[-1]);lp=lp.ravel()
    d=values(p,ref)
    assert ref.meta['matrix_sha256']==info['matrix'] and info['case']=='joint'
    np.testing.assert_allclose(ref(p[::53]),lp[::53],atol=1e-7,rtol=0.)
    if suite=='screen':
        cases=[base]+PRIORS+CASES+(SOURCES if base=='extended' else ['public_nightly','public_trim'])
    elif suite=='subsets':cases=['thin_'+str(91100+k) for k in range(size)]
    elif suite=='periodout':cases=['periodout_'+str(k) for k in range(40)]
    elif suite=='transitout':cases=['transitout_'+str(int(k)) for k in np.unique(ref.rows[ref.rows[:,1]==1,4])]
    elif suite=='extreme':cases=['nohip','nosp','nogravity','old','old16']
    else:raise ValueError(suite)
    out=OUTPUT/f'{base}_{suite}.json'
    result=dict(base=base,stride=stride,results={})
    for case in cases:
        src=info['source']
        if case==base:lw=np.zeros(len(lp))
        elif case.startswith('star_'):
            center,sig=map(float,case.split('_')[1:])
            lw=.5*((d['star']-1.05)/.07)**2-.5*((d['star']-center)/sig)**2
        elif case=='flat_i':lw=-.5*np.log(1.-p[:,5]**2)
        elif case.startswith('sigma_'):
            field=case.split('_')[1];sig=float(case.split('_')[2])
            noise=d['J_Gaia'] if field=='shared' else d['J_CCD']
            lw=.5*noise**2*((1./(50. if field=='shared' else 100.))**2-1./sig**2)
        elif case in ['thermal_C','uniform_mC','uniform_PC']:
            lw=np.log(d[dict(thermal_C='e_C',uniform_mC='m_C',uniform_PC='P_C')[case]])
        else:
            if case.startswith('thin_'):other=assemble(src,'joint_thin',seed=int(case.split('_')[1]))
            elif case.startswith('periodout_'):other=assemble(src,drop_period=int(case.split('_')[1]))
            elif case.startswith('transitout_'):other=assemble(src,drop_transit=int(case.split('_')[1]))
            elif case in SOURCES+['public_nightly','public_trim']:other=assemble(case)
            else:other=assemble(src,'joint_'+case)
            assert other.meta['rv_keys']==ref.meta['rv_keys']
            if case.startswith('periodout_') or case.startswith('transitout_'):
                assert other.meta['n_gaia']<ref.meta['n_gaia']
            lw=other(p)-lp
        q=describe(d,lw)
        if case in ['fixed30','fixed60']:q.pop('J_Gaia')
        result['results'][case]=q
        show(case,q)
        out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--base',default='extended');p.add_argument('--suite',default='screen')
    p.add_argument('--stride',type=int,default=20);p.add_argument('--size',type=int,default=48)
    run(**vars(p.parse_args()))
