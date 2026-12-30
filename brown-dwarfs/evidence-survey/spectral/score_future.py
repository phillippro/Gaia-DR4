"""Evaluate new CD-35 2722 B nights with the frozen predictions and no fitted orbit.
Usage: python spectral/score_future.py nights.csv
Required columns day,rv_m_s,sigma_m_s, optional group. One row per night.
Each calibration group gets a free RV offset. Give independent measurement
uncertainties only. The fitted astrophysical/instrumental jitter is added here.
"""
import csv,sys,math,argparse
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
def read(path):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def dates():
    out=[r['day'] for r in read(D/'future_spectra.csv') if r['role']=='future']
    if len(out)!=6 or len(set(out))!=6:raise ValueError('Invalid prediction key')
    return out
def design(rows):
    times=dates();ds=[r['day'].strip() for r in rows]
    if len(ds)!=len(set(ds)) or not set(ds)<=set(times):
        raise ValueError('Use each future night at most once, with date from '+', '.join(times))
    ix=np.array([times.index(d) for d in ds],int)
    v=np.array([float(r['rv_m_s']) for r in rows])
    s=np.array([float(r['sigma_m_s']) for r in rows])
    group=np.array([(r.get('group') or '').strip() for r in rows])
    if not np.isfinite(v).all() or not np.isfinite(s).all() or np.any(s<=0):
        raise ValueError('Provide finite velocities and strictly positive 1-sigma errors in m/s')
    if len(ix)<=len(np.unique(group)):raise ValueError('Need at least two dates on a common zero point')
    return ix,v,s,group
def values(data,ix,v,s,group):
    """Joint log density on unit orthonormal contrasts, per frozen draw.
    Weighted residuals share an offset. For n observations with errors d,
    det(H diag(d) H.T) = prod(d) sum(1/d)/n for an orthonormal contrast H.
    This accounts for the correlations induced by differencing.
    """
    data=np.asarray(data,dtype=float)
    if data.ndim!=2 or data.shape[1]!=7 or not np.isfinite(data).all() or np.any(data[:,-1]<0):
        raise ValueError('Invalid contrast samples')
    out=np.zeros(len(data))
    for tag in np.unique(group):
        m=group==tag;n=m.sum()
        if n<2:continue
        z=v[m]-data[:,ix[m]]
        var=s[m]**2+data[:,[-1]]**2
        w=1./var;p=w.sum(axis=1)
        mean=(z*w).sum(axis=1)/p
        cost=(w*(z-mean[:,None])**2).sum(axis=1)
        out-=.5*((n-1)*math.log(2.*math.pi)+np.log(var).sum(axis=1)+np.log(p/n)+cost)
    return out
def evaluate(rows):
    idx,v,s,g=design(rows);out=[]
    with np.load(D/'future_contrasts.npz',allow_pickle=False) as table:
        for lab in ['E','null','annual','halfyear','short','long','C','CC','EC']:
            L=values(table[lab],idx,v,s,g)
            b=L.max();w=np.exp(L-b)
            score=b+np.log(w.mean());eff=w.sum()**2/(w@w)
            chunk=[np.max(a)+np.log(np.exp(a-np.max(a)).mean()) for a in np.array_split(L,8)]
            out.append(dict(model=lab,dates=len(v),contrasts=len(v)-len(np.unique(g)),log_predictive=score,
                        ESS=eff,chunk_range=np.ptp(chunk),max_weight=w.max()/w.sum(),low_support=int(eff<100)))
    for q in out:q['ln_E_over_model']=out[0]['log_predictive']-q['log_predictive']
    return out
def checks():
    from scipy.linalg import helmert
    from scipy.stats import multivariate_normal
    t=dates();rng=np.random.default_rng(92217)
    rows=[dict(day=x,rv_m_s=rng.normal()*150.,sigma_m_s=45.+10.*i,group=str(i//3)) for i,x in enumerate(t)]
    rng.shuffle(rows)
    with np.load(D/'future_contrasts.npz') as f:
        assert {a.shape for a in f.values()}=={(6144,7)}
        assert all(np.all(a[:,0]==0) for a in f.values())
        data=f['E'][:30].astype(float)
    worst=0.
    for group in ['one','none','two']:
        for r in rows:
            i=t.index(r['day']);r['group']=str(i//3 if group=='two' else int(i==5) if group=='one' else 0)
        ix,v,s,g=design(rows);q=values(data,ix,v,s,g)
        z=np.zeros(len(q))
        for tag in np.unique(g):
            ii=g==tag
            if sum(ii)<2:continue
            H=helmert(sum(ii))
            for a,vec in enumerate(data):
                z[a]+=multivariate_normal.logpdf(H@(v[ii]-vec[ix[ii]]),cov=H@np.diag(s[ii]**2+vec[-1]**2)@H.T)
        off=values(data,ix,v+96500.*(1.+np.array(g,int)),s,g)
        for ref in (off,z):
            np.testing.assert_allclose(q,ref,rtol=1.e-10,atol=1.e-9)
            worst=max(worst,float(max(abs(q-ref))))
        a=evaluate(rows);b=evaluate(list(reversed(rows)))
        np.testing.assert_allclose([r['log_predictive'] for r in a],[r['log_predictive'] for r in b],atol=1.e-10)
    for bad in ([rows[0]],[rows[1],rows[1]],[dict(rows[1],sigma_m_s=-1),rows[0]],[dict(rows[0],day='2033-12-31'),rows[1]]):
        try:design(bad)
        except ValueError:continue
        raise AssertionError('Bad input accepted')
    print('PASS dense contrasts, arbitrary group offsets, order, singleton, duplicate, date and error checks. Max absolute error',worst)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('csv',type=Path,nargs='?')
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    if a.check:return checks()
    if a.csv is None:p.error('Provide a CSV or specify --check.')
    z=evaluate(read(a.csv))
    w=csv.DictWriter(sys.stdout,list(z[0]));w.writeheader();w.writerows(z)
    if any(r['low_support'] for r in z):
        print('Low predictive support for one or more models. Increase posterior draws before interpreting extreme odds.',file=sys.stderr)
if __name__=='__main__':main()

