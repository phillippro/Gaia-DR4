"""Joint-posterior sensitivity via exact score ratios. Flag poor overlap for refits."""
import argparse
import json
import numpy as np
from scipy.special import logsumexp
from setup_fit import FITS,JD,OPTIONS,OUTPUT,make,WORK
from diagnostics import elements
PCTS=[.025,.16,.5,.84,.975]
FIELDS=['m_b','i_b','node_b','P_C','i_C','e_C','m_C','mutual','star','J_Gaia']
def unthinned(name='main',stride=20):
    folder=FITS/name;info=json.loads((folder/'run.json').read_text())
    p=[];lp=[]
    for k in range(4):
        with np.load(folder/('production%d.npz'%k)) as z:
            p.append(z['p'][info['burn']::stride])
            lp.append(z['lp'][info['burn']::stride])
    return np.concatenate(p,axis=1).transpose(1,0,2),np.concatenate(lp,axis=1).T

def summarize(d,logw):
    w=np.exp(logw-logsumexp(logw));n=len(w);ess=1./(w@w)
    # Between-chain dispersion in means, without treating individual samples as independent.
    def quant(y):
        i=np.argsort(y)
        return np.interp(PCTS,np.cumsum(w[i])-.5*w[i],y[i]).tolist()
    q={k:quant(d[k]) for k in FIELDS}
    retro=(d['mutual']>90).astype(float)
    overlap=dict(ess=ess,n=n,max_weight=w.max(),max_chain=w.reshape(24,-1).sum(1).max())
    q['retro']=w@retro;q['C_lt90']=w@(d['i_C']<90);q['b_gt90']=w@(d['i_b']>90)
    q['mass3']=w@(d['m_b']>3)
    q['quantile_99_b']=float(np.interp(.99,np.cumsum(w[np.argsort(d['m_b'])]),np.sort(d['m_b'])))
    q['check']=overlap
    return q

def analyze(cases,stride,name='main',label='importance'):
    p,lp=unthinned(name,stride);p=p.reshape(-1,p.shape[-1]);lp=lp.ravel()
    isjoint=p.shape[1]==25
    d=elements(p,JD)
    print('base',name,len(p),flush=True)
    dest=OUTPUT/(label+'.json')
    allres={}
    for case in cases:
        if case.startswith('star_'):
            center,sig=map(float,case.split('_')[1:])
            logw=.5*((d['star']-1.05)/.07)**2-.5*((d['star']-center)/sig)**2
        elif case=='uniform_cos':
            logw=np.zeros_like(lp)
        elif case in ('isotropic_mass','flat_i'):
            # Replace a flat cos(i) with a flat inclination in radians.
            logw=-.5*np.log(1.-p[:,5]**2)
        elif case.startswith('thin_'):
            logw=make('joint_thin' if isjoint else 'thin',seed=int(case[5:]))(p)-lp
        elif case.startswith('transitout_'):
            logw=make(name,drop_transit=int(case.split('_')[1]))(p)-lp
        elif case.startswith('periodout_'):
            logw=make(name,drop_period=int(case.split('_')[1]))(p)-lp
        elif case.startswith('sigma_white_'):
            sig=float(case.split('_')[2])
            logw=.5*(p[:,24]/100.)**2-.5*(p[:,24]/sig)**2
        elif case.startswith('sigma_shared_'):
            sig=float(case.split('_')[2])
            logw=.5*(p[:,23]/50.)**2-.5*(p[:,23]/sig)**2
        elif case=='thermal_C':
            logw=np.log(d['e_C'])
        elif case=='uniform_mC':
            logw=np.log(d['m_C'])
        elif case=='uniform_PC':
            logw=np.log(d['P_C'])
        elif case==name:
            new=make(case)(p)
            np.testing.assert_allclose(new,lp,atol=1e-7,rtol=0)
            logw=np.zeros_like(lp)
        else:
            mod=make('joint_'+case if isjoint else case)
            logw=mod(p)-lp
        q=summarize(d,logw)
        if case in ('fixed30','fixed60'):q.pop('J_Gaia')
        allres[case]=q
        print(case,'ESS %.0f w=%.3f i=%.1f m=%.3f(%.3f) iC=%.2f mC=%.2f retro=%.3f'%(q['check']['ess'],q['check']['max_weight'],q['i_b'][2],q['m_b'][2],q['m_b'][-1],q['i_C'][2],q['m_C'][2],q['retro']),flush=True)
        if q['check']['ess']<400 or q['check']['max_weight']>.025:q['check']['weak_overlap']=True
        dest.write_text(json.dumps(dict(base=name,stride=stride,results=allres),indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',default='main');p.add_argument('--stride',default=20,type=int);p.add_argument('--label',default='importance')
    p.add_argument('cases',nargs='*')
    a=p.parse_args()
    analyze(a.cases or ['main','star_0.976_0.049','star_1.05_0.04','star_1.0_0.12','isotropic_mass','kj','early','local','hip2','hip5','rawhip','transit','thin','gate4','period','agis','robust','fixed30','fixed60','independent','no_floor','gravity_wide','north_wide','imaging_wide','no2016','grav1','grav2'],a.stride,a.base,a.label)
