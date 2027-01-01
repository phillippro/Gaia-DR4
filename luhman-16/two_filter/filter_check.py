"""Nested, bootstrap-calibrated checks for the two HST frame and noise terms."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import os
from pathlib import Path
import numpy as np
from scipy.optimize import LinearConstraint, minimize
from model import LL, VAR, evaluate, hc2, initialise, join, noise
from physical_check import HIGH, LOW, LAWS, PUBLISH, assess, tsv

TIES = ('offsets','jitter','both')
BLOCK = 100
STAGE = 32


class Restricted:
    """Fit equal offsets, equal excess variances, or both as exact equalities."""
    def __init__(self,d,tie):
        self.d = d
        q = d['solution'].copy()
        self.M = np.eye(17)
        self.V = np.eye(6)
        if tie in ('offsets','both'):
            self.M = self.M[:,:15]
            self.M[15:] = self.M[13:15]
            q[13:15] = q[15:17] = (q[13:15]+q[15:17])/2
        if tie in ('jitter','both'):
            self.V = self.V[:,[0,1,2,3,5]]
            self.V[4,3] = 1.
            q[28:30] = np.mean(q[28:30])
        self.base = q
        k = self.M.shape[1]
        self.k = k
        order = np.r_[4:k,0:4]
        J = d['diag'][:,4:]@self.M
        R = np.linalg.qr(J[:,order]*np.sqrt(d['diag'][:,1,None]))[1]
        self.T = self.M@np.linalg.inv(R)[np.argsort(order)]
        self.V *= np.array([.2,.2,.4]+[.08]*(self.V.shape[1]-3))[None,:]
        P = np.zeros((4,k+self.V.shape[1]))
        P[:,:k] = self.T[:4]
        self.box = LinearConstraint(P,LOW-q[:4],HIGH-q[:4])
        self.bounds = [(None,None)]*k+[(0.,None)]*self.V.shape[1]
        self.initial = np.linalg.lstsq(self.V,q[VAR],rcond=None)[0]

    def state(self,x):
        p = self.base.copy()
        p[:17] += self.T@x[:self.k]
        p[VAR] = self.V@x[self.k:]
        return p

    def fit(self,y,broad=False):
        def fun(x):
            st,z,v = evaluate(self.d,self.state(x),y=y,tol=0.)
            wr = z[:,1]*z[:,0]+z[:,2]*z[self.d['peer'],0]
            g = np.r_[self.T.T@(z[:,4:].T@wr),self.V.T@v]
            return -st[LL],-g
        starts = [self.initial]
        if broad:
            starts.append(self.initial+2.)
        result = []
        for v in starts:
            r = minimize(fun,np.r_[np.zeros(self.k),v],jac=True,method='SLSQP',
                         bounds=self.bounds,constraints=[self.box],
                         options=dict(maxiter=500,ftol=1.e-9))
            if r.success:
                result.append(r)
        if not result and not broad:
            return self.fit(y,True)
        if not result:
            raise ValueError('No feasible restricted fit')
        best = min(result,key=lambda r:r.fun)
        return evaluate(self.d,self.state(best.x),y=y,tol=0.)[:2]

    def source(self):
        p,z = self.fit(self.d['y'],True)
        rows = self.d['rows'].copy()
        rows[:,1] = self.d['peer']
        reduced = np.column_stack((z[:,:4],z[:,4:]@self.M))
        corrected,lev = hc2(dict(self.d,rows=rows),reduced)
        return dict(self.d,solution=p,diag=z,hc2=corrected,leverage=lev)


def batch(job):
    tie,law,part = job
    model,src = inputs[tie]
    values,_ = noise(src,law,STAGE,part,BLOCK)
    gain = []
    for y in values:
        p,_ = model.fit(y)
        best = max(evaluate(model.d,start,y=y,tol=2.e-7)[0][LL]
                   for start in (p,model.d['starts'][1]))
        if best<p[LL]-1.e-6:
            raise ValueError('Restricted likelihood exceeds unrestricted fit')
        gain.append(max(0.,2*(best-p[LL])))
    return tie,law,gain


def main():
    global inputs
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=PUBLISH)
    parser.add_argument('--count',type=int,default=5000)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.count<100 or args.count%BLOCK:
        raise ValueError('Trial count must be a multiple of 100')
    d = initialise(join())
    inputs = {}
    for tie in TIES:
        model = Restricted(d,tie)
        inputs[tie] = model,model.source()
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    curves = {(t,l):[] for t in TIES for l in LAWS}
    jobs = [(t,l,k) for t,l in curves for k in range(args.count//BLOCK)]
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        for tie,law,gains in pool.map(batch,jobs):
            curves[tie,law].extend(gains)
    rows = []
    for (tie,law),gains in curves.items():
        p = inputs[tie][1]['solution']
        delta = 2*(d['solution'][LL]-p[LL])
        k = int((np.asarray(gains)>=delta).sum())
        prob,upper = assess(k,len(gains))
        rows.append(dict(tied=tie,law=law,observed_gain=delta,n=len(gains),as_large=k,
                         p_tail=prob,upper95=upper,q95=np.quantile(gains,.95,method='higher'),
                         F814W_e=p[13],F814W_n=p[14],F606W_e=p[15],F606W_n=p[16],
                         F814W_jitter=np.sqrt(p[28]),F606W_jitter=np.sqrt(p[29]),
                         shared_jitter=np.sqrt(p[30])))
        print(tie,law,'gain',round(delta,3),'upper bound',round(upper,5),flush=True)
    tsv(args.out/'filter_tests.tsv',rows)


if __name__=='__main__':
    main()
