"""Between-transit diagnostic using only gate 4 observations in the field.

Screening on RUWE and orbital signals of the controls can both affect these
fits. The inferred crossing-level scatter is not a DR4 uncertainty model.
Use fitted CCD variances from within-transit contrasts. Check both the
five-parameter motion and motion with two constant acceleration terms.
"""
from pathlib import Path
import json,csv
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
from scipy.linalg import cho_factor, cho_solve
from gate_calibrate import Contrasts, OUT
from gate_stars import selection


class Profile:
    def __init__(self,rows,floor):
        assert np.all(rows[:,3]==4)
        g=rows[:,1].astype(int)
        _,i=np.unique(g,return_inverse=True)
        self.id=i
        first=np.r_[0,np.flatnonzero(np.diff(i))+1]
        assert np.array_equal(i[first],np.arange(len(first)))
        self.first=first
        var=rows[:,4]**2+floor**2
        A=np.column_stack([rows[:,7:],rows[:,5]])
        assert A.shape[1]==9
        self.A=A
        self.var=var
        w=1./var
        self.ww=np.add.reduceat(w,first)
        self.Z=np.add.reduceat(A*w[:,None],first,axis=0)
        self.Q=A.T@(A*w[:,None])
        self.Q[5,5]+=1.
    def evaluate(self,s,order=8,dense=False,diagnostic=False):
        k=s*s
        if dense:
            # Full CCD covariance, independent of the rank-one calculation.
            V=np.diag(self.var)+k*(self.id[:,None]==self.id[None,:])
            L=cho_factor(V,lower=True,check_finite=False)
            G=self.A.T@cho_solve(L,self.A,check_finite=False)
            G[5,5]+=1.
            det=2.*np.log(np.diag(L[0])).sum()-np.log(self.var).sum()
        else:
            d=1.+k*self.ww
            G=self.Q-self.Z.T@(self.Z*(k/d)[:,None])
            det=np.log(d).sum()
        H=G[:order,:order];b=G[:order,-1]
        v=np.linalg.solve(H,b)
        chi=G[-1,-1]-v@b
        sign,ln=np.linalg.slogdet(H)
        assert sign>0
        if diagnostic:
            z=(self.Z[:,-1]-self.Z[:,:order]@v)/np.sqrt(self.ww*(1.+k*self.ww))
            return float(z@z)
        return float(.5*(chi+det+ln))


def numerical(terms):
    # Independent maximization on a dense grid to bracket any secondary modes.
    grid=np.arange(0,651,10,dtype=float)
    vals=terms(grid)
    index=int(np.argmin(vals))
    lim=grid[max(0,index-1)],grid[min(len(grid)-1,index+1)]
    f=lambda v:float(terms(np.array([v]))[0])
    q=minimize_scalar(f,method='bounded',bounds=lim,options={'xatol':.0001})
    assert q.success and q.x<649.9
    x=q.x if q.fun<f(0.) else 0.
    return float(x)


def aggregate(profiles,order):
    def allterms(t):
        return np.asarray([[p.evaluate(s,order) for p in profiles] for s in t])
    common=numerical(lambda s:allterms(s).sum(axis=1))
    table=allterms([common,0.,60.])
    # Derive per-star profiles using the precomputed group sums.
    measured=[numerical(lambda t:np.array([p.evaluate(s,order) for s in t])) for p in profiles]
    return measured,dict(best_common_uas=common,
              at_zero_minus_best=(table[1]-table[0]).sum(),at_60_minus_best=(table[2]-table[0]).sum(),
              stars_preferring_60_over_0=int((table[2]<table[1]).sum()),
              starwise_uas=np.quantile(measured,[.025,.16,.50,.84,.975]).tolist(),
              stars_above_60=int((np.array(measured)>60).sum()))
def run():
    x=np.load(OUT/'field.npz')['matrix']
    ids=list(csv.DictReader((OUT/'field_stars.csv').open()))
    assert len(ids)==102 and x.shape[1]==15
    y=x[x[:,3]==4]
    records=[];profiles=[];errs=[]
    for i,r in enumerate(ids):
        z=y[y[:,0]==i]
        if len(z)<90 or len(np.unique(z[:,1]))<15:continue
        m=Contrasts(z,'common')
        floor=float(m.physical(m.fit())[0])
        p=Profile(z,floor)
        if len(profiles)<2:
            for s in [0.,18.,60.,150.]:
                for n in [6,8]:
                    errs.append(abs(p.evaluate(s,n)-p.evaluate(s,n,True)))
            assert max(errs)<1.e-5
        rec=dict(source_id=r['source_id'],n_ccd=len(z),n_transits=len(p.first),ccd_floor_uas=floor)
        records.append(rec)
        profiles.append(p)
    result=dict(n=len(records),max_dense_log_error=max(errs))
    for n,pair in [(6,'constant_motion'),(8,'acceleration')]:
        vals,a=aggregate(profiles,n)
        result[pair]=a
        print(pair,a,flush=True)
        for r,v in zip(records,vals):r[pair+'_uas']=v
    (OUT/'transit_test.json').write_text(json.dumps(result,allow_nan=False,indent=2)+'\n')
    with (OUT/'transit_test.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,list(records[0]));w.writeheader();w.writerows(records)


if __name__=='__main__':run()
