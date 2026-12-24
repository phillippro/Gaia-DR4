"""Conditional incremental value of PFS visits. No ESPRESSO award is assumed.

Use each proposed instrument's own free zero point. The dense linear estimator is
selected on the first two chain batches and scored on the remaining two. Share
the astrophysical covariance across simultaneous measurements. Optionally
condition a fitted exponential Gaussian process on the observed velocities.
"""
from pathlib import Path
from itertools import combinations
import sys,csv,json
import numpy as np
from scipy.linalg import helmert,block_diag
from predictions import OUTPUT, ROOT, PAPER, read, orbit, table, take
from plan import periastron
from setup_fit import fitted

OBS=PAPER/'observing'
DESIGNS={'none':[], 'one_center':[29], 'rise_only':[26,28],
         'center_and_fall':[29,32], 'short_pair':[27,32],
         'full_bracket':[26,28,32,34]}
CANDIDATES=[25,26,27,28,29,30,31,32,33,34,35]
PRIMARY=[26,28,32,34]
def ut(day):return '2027-09-'+str(day) if day<=30 else f'2027-10-{day-30:02d}'


def filtered(d,case):
    """Posterior mean and variance of the last latent RV at fixed sampled offsets."""
    m=fitted(case)
    t,_,y,s,k=m.rows[m.rows[:,1]==0,:5].T
    g=k.astype(int)
    assert np.all(np.diff(t)>0)
    labels=list(m.meta['n_rv'])
    names=m.meta['rv_keys']
    mean=[];var=[]
    for i in range(0,len(d['P_b']),192):
        z=take(d,slice(i,i+192))
        offsets=np.column_stack([z['offset_'+name] for name in labels])[:,g]
        w=s**2+np.column_stack([z['J_'+name] for name in names])[:,g]**2
        R=y-orbit(z,'b',t)[1]-orbit(z,'C',t)[1]-offsets
        v=z['rv_gp_mps']**2
        a=0.;p=v
        for j,h in enumerate(np.diff(t,prepend=t[0])):
            coef=np.exp(-h/z['rv_tau_d'])
            a=a*coef
            p=v+(p-v)*coef**2
            gain=p/(p+w[:,j])
            p=p*(1.-gain)
            a+=gain*(R[:,j]-a)
        if i==0:
            for j in [0,23,73]:
                K=v[j]*np.exp(-abs(t[:,None]-t)/z['rv_tau_d'][j])
                cov=np.linalg.solve(K+np.diag(w[j]),K[-1])
                np.testing.assert_allclose([a[j],p[j]],[cov@R[j],v[j]-cov@K[-1]],atol=2.e-8,rtol=1.e-8)
        mean.append(a);var.append(p)
    return t[-1],np.concatenate(mean),np.concatenate(var)


def moments(case):
    d=read(case)
    cols=list(csv.DictReader((OBS/'pfs.csv').open()))
    idx={z['UT_date']:i for i,z in enumerate(cols)}
    t=np.array([float(z['BJD_TDB']) for z in cols])
    ref=json.loads((OUTPUT/'extended_plan.json').read_text())
    X=orbit(d,'b',t)[1]+orbit(d,'C',t)[1]
    err=ref['rms_formal']**2+d['J_PFS2']**2
    u=periastron(d)*24.
    train=d['chain']//6<2
    if case.endswith('_gp'):
        last,mu,var=filtered(d,case)
        assert last<t[0]
        tau=d['rv_tau_d']
        amp=d['rv_gp_mps']**2
        A=np.exp(-(t-last)/tau[:,None])
        X+=A*mu[:,None]
    blocks=[]
    for test in [train,~train]:
        if case.endswith('_gp'):
            K=np.zeros((len(t),len(t)))
            for j in range(0,len(t)):
                h=abs(t-t[j])
                K[j]=np.mean(amp[test,None]*np.exp(-h/tau[test,None])+
                               (var[test]-amp[test])[:,None]*A[test,j,None]*A[test],axis=0)
            assert np.linalg.eigvalsh(K).min()>-1.e-8
        else:
            K=4*np.exp(-abs(t[:,None]-t)/5.)
        Z=np.column_stack([X,u])
        Q=np.cov(Z[test].T)
        C=Q[:-1,:-1]+K
        blocks.append((C,Q[:-1,-1],Q[-1,-1],np.mean(err[test]),Z[test].mean(0)))
    return idx,blocks


def score(mom,first,second,sigma):
    idx,blocks=mom
    if len(first)<2:first=[]
    if len(second)<2:second=[]
    if not first+second:
        return [np.sqrt(b[2]+(b[4][-1]-blocks[0][4][-1])**2) for b in blocks]
    ii=[idx[ut(j)] for j in first+second]
    H=block_diag(*(helmert(len(days)) for days in (first,second) if days))
    ans=[]
    for i,(C,a,v,e,m) in enumerate(blocks):
        V=H@(C[np.ix_(ii,ii)]+np.diag([sigma*sigma]*len(first)+[e]*len(second)))@H.T
        cross=H@a[ii]
        if i==0:
            w=np.linalg.solve(V,cross)
            m0=m
        bias=m[-1]-m0[-1]-w@(H@(m[ii]-m0[ii]))
        loss=v-2*w@cross+w@V@w+bias**2
        ans.append(float(np.sqrt(loss)))
    return ans


def run(case):
    m=moments(case)
    rows=[]
    dates=lambda ds:' '.join(ut(x) for x in ds)
    for noise in [1.5,3.,5.]:
        for q,existing in DESIGNS.items():
            options=[list(v) for v in combinations(CANDIDATES,2)
                     if v[0]<=29 and v[1]>=31 and not set(v).intersection(existing)]
            # Avoid duplicating scheduled nights in the supplemental pair.
            pair=min(options,key=lambda v:score(m,existing,v,noise)[0]) if options else []
            r0=score(m,existing,[],noise)
            r2=score(m,existing,pair,noise)
            r4=score(m,existing,PRIMARY,noise)
            rows.append(dict(scenario=q,first_nights=dates(existing),first_white_mps=noise,
                    expected_h=r0[1],best_extra_pair=dates(pair),pair_h=r2[1],pair_gain_min=60*(r0[1]-r2[1]),
                    full_4_h=r4[1],full_gain_min=60*(r0[1]-r4[1])))
            if noise==3.:
                print(case,q,existing,pair,np.round([r0[1],r2[1],r4[1]],3),flush=True)
    for a,b in zip(rows[::len(DESIGNS)],rows[1::len(DESIGNS)]):
        assert a['expected_h']==b['expected_h']
    if case=='extended':
        design=[x for x in csv.DictReader((OBS/'missed_night.csv').open())
                if x['program']=='singleloss4' and x['omitted_UT']=='none'][0]
        assert abs(rows[0]['full_4_h']-float(design['correlated_rms_h']))<.03
    table(OBS/(case+'_coverage.csv'),rows)


if __name__=='__main__':
    for name in sys.argv[1:] or ['extended']:run(name)
