"""Reproducible synthetic example and compact regression tests."""
from pathlib import Path
import sys
import numpy as np
from scipy.stats import chi2,f
import csv
import host_sum_test as h
D=Path(__file__).resolve().parents[1]
def fixture():
    order=[2,4,6,7,9,12,14]
    d=[r for r in h.read(D/'spectral'/'sum_frame.csv') if r['lag']=='0.0' and int(r['i']) in order]
    sample=[]
    rng=np.random.default_rng(74203)
    for j,r in enumerate(d):
        b=float(r['bjd']);t=b-float(d[0]['bjd'])
        u=2.*np.pi*t/171.4
        sky=2.*np.pi*t/92.0
        primary=180.*np.r_[np.sin(sky),.9*np.cos(sky)]
        secondary=95.*np.r_[np.cos(u),.8*np.sin(u)]
        pf=np.r_[float(r['e']),float(r['n'])]
        absolute=primary+4.e4*pf+np.r_[53.,84.]*t+np.r_[879.,-322.]+rng.normal(size=2)*30.
        wide=np.r_[1.e6-95*t+.12*t*t,-2.e6+12*t-.09*t*t+0.00015*t**3]
        rel=secondary-primary+wide+rng.normal(size=2)*30.
        sample.append(dict(A_bjd=b,rel_bjd=b,pf_E=pf[0],pf_N=pf[1],A_E=absolute[0],A_N=absolute[1],
              rel_E=rel[0],rel_N=rel[1],s_A_E=30.,s_A_N=30.,s_rel_E=30.,s_rel_N=30.,
              wide_E=wide[0],wide_N=wide[1],season=int(j>=3)))
    assert len(sample)==7
    return sample
def compare(a,b):
    np.testing.assert_allclose(a,b,rtol=1.e-8,atol=1.e-9)
def forbidden(fn):
    try:fn()
    except (ValueError,np.linalg.LinAlgError):return
    raise AssertionError('Required input check failed.')
def check(rows):
    z=h.solve(rows)
    n=len(rows);assert n==7
    y=h.cols(rows,h.COORD)
    v=h.cols(rows,['wide_E','wide_N'])
    r=y[:,:2]+y[:,2:]-v
    p=h.cols(rows,['pf_E','pf_N'])
    t=h.cols(rows,['A_bjd']).ravel();t=(t-t.mean())/365.25
    H=np.column_stack([np.kron(np.c_[np.ones(n),t,t*t],np.eye(2)),p.ravel()])
    # Independent normal equations in the combined 2D frame.
    def exact(C):
        U=np.kron(np.eye(n),np.c_[np.eye(2),np.eye(2)])
        W=np.linalg.inv(U@C@U.T)
        A=H.T@W@H
        return r.ravel()@(W-W@H@np.linalg.solve(A,H.T@W))@r.ravel()
    x=exact(np.eye(4*n)*900.)
    compare(z['subsets'][0]['chi2'],x);compare(z['maximum_p'],chi2.sf(x,7))
    compare(h.solve(rows,controls=(48.,49.))['maximum_p'],f.sf(x/7.*48./49.,7,48))
    assert h.solve(rows,season=True)['subsets'][0]['degrees']==5
    rng=np.random.default_rng(153)
    M=rng.normal(size=(4*n,20));C=900.*np.eye(4*n)+100.*(M@M.T)
    y=h.solve(rows,C)
    compare(y['subsets'][0]['chi2'],exact(C))
    for k in (0,1,2):
        truth=h.solve(rows,C,omit=k)
        assert len(truth['subsets'])==[1,7,21][k]
        assert truth['maximum_p']==max(a['p']for a in truth['subsets'])
        items=[v.copy() for v in rows]
        for j,a in enumerate(items):
            for q in ('E','N'):
                u=rng.normal()*20000
                a['A_'+q]=float(a['A_'+q])+u
                a['rel_'+q]=float(a['rel_'+q])-u+3*t[j]*t[j]+20*t[j]+500.+7.*float(a['pf_'+q])
        after=h.solve(items,C,omit=k)
        compare([x['chi2'] for x in truth['subsets']],[x['chi2'] for x in after['subsets']])
    # An arbitrary excursion on A may be hidden in B-A. A copy on B
    # with the same relative series remains visible in the added positions.
    external=[r.copy() for r in rows]
    for i,row in enumerate(external):
        row['A_E']=1.e3*np.cos(5*t[i]);row['A_N']=1.e3*np.sin(5*t[i])
        for a in ('E','N'):row['rel_'+a]=float(row['wide_'+a])-row['A_'+a]
    compare(h.solve(external)['maximum_p'],1.)
    for row in external:row['A_E']=row['A_N']=0.
    assert h.solve(external)['maximum_p']<1.e-16
    bad=[r.copy() for r in rows];bad[2]['rel_E']=float(bad[2]['rel_E'])+1.e5
    omit=h.solve(bad,omit=1)
    compare(omit['subsets'][2]['p'],h.solve(rows[:2]+rows[3:])['maximum_p'])
    bad[1]['rel_bjd']=float(bad[1]['A_bjd'])+.001
    forbidden(lambda:h.solve(bad));assert not h.solve(bad,allow_lag=True)['same_epoch']
    forbidden(lambda:h.solve(rows,-C))
    forbidden(lambda:h.solve(rows,np.eye(14)))
    forbidden(lambda:h.solve(rows[:4],omit=2))
    forbidden(lambda:h.solve(rows,controls=(0.,0.)))
    print('Synthetic example. Independent Gaussian errors.',z['subsets'][0],flush=True)
if __name__=='__main__':
    p=D/'inputs'/'synthetic_sum.csv'
    s=fixture()
    if '--write' in sys.argv:
        with p.open('w',newline='') as fp:
            w=csv.DictWriter(fp,list(s[0]));w.writeheader();w.writerows(s)
    check(h.read(p))
