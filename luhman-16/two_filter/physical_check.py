"""Supplementary orientation and nuisance tests at a fixed physical mass."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, LinearConstraint
from model import (AMP, BENCH, DIR, LL, TARGET, VAR, Injection, MODELS, evaluate, geometry,
                   hc2, initialise, join, noise, scale, survey, wave)
from reduce_joint import LAWS, ROOT, PUBLISH, MIN_POWER, assess, load, tsv

LOW = np.array([12.,.001,-2.,.3])
HIGH = np.array([60.,.85,3.,3.])
CASES = ('weak_axis','profile_axis','profile_random')
BATCH = 200
STRESS_STAGE = 29


def rot(t):
    return np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])


def orientation(angles):
    """Return unit orbit and its derivatives in phase, node, cos(inclination)."""
    phase,node,c = angles
    A,B = rot(node),rot(phase)
    R = A@np.diag([1.,c])@B
    D = np.array([[0.,-1.],[1.,0.]])
    j = np.stack([R@D,D@R,np.outer(A[:,1],B[1])]).reshape(3,4)
    return R.ravel(),j


def physical(p,h):
    """Angular scale at the fixed physical mass and gradient along the binary fit."""
    a = scale(p,TARGET)[h]*BENCH
    grad = np.zeros_like(p)
    grad[0] = 4./(3.*p[0])
    grad[3] = (2./3.)*(1./(1.+p[3])-h/p[3])
    grad[8] = 3./p[8]
    U,S,Vt = np.linalg.svd(p[9:13].reshape(2,2))
    grad[9:13] = -2.*np.outer(U[:,0],Vt[0]).ravel()/S[0]
    return a,a*grad


def proposal(d,h):
    p = d['solution']
    z = d['diag']
    W = np.diag(z[:,1])
    W[np.arange(len(z)),d['peer']] += z[:,2]
    C = np.linalg.cholesky(W).T
    Q = np.linalg.qr(C@z[:,4:])[0]
    X = C@wave(d,h)*physical(p,h)[0]
    X = X-Q@(Q.T@X)
    F,b = X.T@X,X.T@(C@z[:,0])

    def minimum(with_data):
        def fun(x):
            a,j = orientation(x)
            r = F@a
            force = b if with_data else np.zeros_like(b)
            return a@(r-2.*force),2*j@(r-force)
        solutions = []
        for phase in np.arange(5)*np.pi/5:
            for node in np.arange(8)*np.pi/4:
                r = minimize(fun,[phase,node,0.],jac=True,method='L-BFGS-B',
                             bounds=[(None,None),(None,None),(-1.,1.)],
                             options=dict(ftol=1.e-13,gtol=1.e-9,maxls=40))
                if r.success:
                    solutions.append((r.fun,r.x))
        return min(solutions,key=lambda x:x[0])
    return minimum(False),minimum(True),F


class Objective:
    """Profile the exact mass. Amplitude follows parallax and outer elements."""
    def __init__(self,d,h):
        self.d,self.h,self.X = d,h,wave(d,h)
        self.n = d['np']
        self.base = d['solution'].copy()
        self.sv = np.array([.2,.2,.5,.06,.12,.04])
        z = d['diag']
        # Put nonlinear columns last so their steps can move along the fitted arc.
        order = np.r_[4:self.n,0:4]
        R = np.linalg.qr(z[:,4+order]*np.sqrt(z[:,1,None]))[1]
        self.T = np.linalg.inv(R)[np.argsort(order)]
        mat = np.zeros((4,self.n+9))
        mat[:,:self.n] = self.T[:4]
        self.box = LinearConstraint(mat,LOW-self.base[:4],HIGH-self.base[:4])
        self.bounds = ([(None,None)]*self.n+[(0.,None)]*5+
                       [(0.,None if d['shared'] else 0.)]+[(None,None)]*2+[(-1.,1.)])

    def start(self,geom,wide):
        v = self.base[VAR].copy()
        if wide:
            v += [.10,.10,.2,.05,.05,.12 if self.d['shared'] else 0.]
        return np.r_[np.zeros(self.n),v/self.sv,geom]

    def evaluate(self,x):
        p = self.base.copy()
        p[:self.n] += self.T@x[:self.n]
        p[VAR] = self.sv*x[self.n:-3]
        a,da = physical(p[:self.n],self.h)
        coef,dc = orientation(x[-3:])
        p[AMP] = a*coef
        st,z,vs = evaluate(self.d,p,design=self.X,tol=0.)
        z[:,4:] += np.outer(self.X@coef,da)
        r = z[:,0]
        wr = z[:,1]*r+z[:,2]*r[self.d['peer']]
        grad = np.r_[self.T.T@(z[:,4:].T@wr),self.sv*vs,a*(dc@(self.X.T@wr))]
        return -st[LL],-grad,st,z

    def optimum(self,initial):
        def func(x):
            return self.evaluate(x)[:2]
        candidates = []
        for geom in initial:
            for wide in (False,True):
                r = minimize(func,self.start(geom,wide),jac=True,method='SLSQP',
                             bounds=self.bounds,constraints=[self.box],
                             options=dict(maxiter=500,ftol=2.e-10))
                if r.success:
                    candidates.append((r.fun,r.x))
        if len(candidates)<4:
            raise ValueError('Too few converged physical fits')
        # A narrow basin can appear when one visit changes mixture class.
        # Reinitialise all nuisance parameters by subtracting the proposed
        # wave and independently fitting the remaining binary at perturbed
        # angles. Repeat the joint physical optimisation from those starts.
        global_trials = len(candidates)
        v,x = min(candidates,key=lambda z:z[0])
        rng = np.random.default_rng(16013)
        for width in (.40,.10,.02):
            for _ in range(20):
                geom = x[-3:]+width*rng.normal(size=3)
                geom[2] = np.clip(geom[2],-1.,1.)
                residual = self.d['y']-self.X@(physical(self.base,self.h)[0]*orientation(geom)[0])
                p0 = max((evaluate(self.d,st,y=residual)[0] for st in self.d['starts']),
                         key=lambda p:p[LL])
                dx = np.linalg.solve(self.T,p0[:self.n]-self.base[:self.n])
                start = np.r_[dx,p0[VAR]/self.sv,geom]
                r = minimize(func,start,jac=True,method='SLSQP',
                             bounds=self.bounds,constraints=[self.box],
                             options=dict(maxiter=500,ftol=2.e-10))
                if r.success:
                    candidates.append((r.fun,r.x))
            v,x = min(candidates,key=lambda z:z[0])
        count = sum(k-v<1.e-5 for k,_ in candidates)
        # At some other masses on the diagnostic grid, the tight solution
        # depends on both viewing angles and the binary nuisance parameters.
        # Perturb the *whole* candidate in QR coordinates when reinitialising
        # from angles alone does not replicate the optimum.
        for width in (.25,.06,.015):
            if count>=2:
                break
            for _ in range(20):
                start = x+rng.normal(size=len(x))*width
                start[self.n:-3] = np.maximum(0.,start[self.n:-3])
                if not self.d['shared']:
                    start[self.n+5] = 0.
                start[-1] = np.clip(start[-1],-1.,1.)
                r = minimize(func,start,jac=True,method='SLSQP',
                             bounds=self.bounds,constraints=[self.box],
                             options=dict(maxiter=500,ftol=2.e-10))
                if r.success:
                    candidates.append((r.fun,r.x))
            v,x = min(candidates,key=lambda z:z[0])
            count = sum(k-v<1.e-5 for k,_ in candidates)
        if count<2:
            raise ValueError(f'Fixed-mass optimum not replicated: best {v}, '+
                             f'next {sorted(k for k,_ in candidates)[1]}')
        _,_,p,z = self.evaluate(x)
        return x[-3:],p,z,len(candidates),count,global_trials,sum(
            k-v<1.e-5 for k,_ in candidates[:global_trials])


def profile(variant,h):
    d = initialise(join(**MODELS[variant]))
    (strength,weak),(_,initial),F = proposal(d,h)
    objective = Objective(d,h)
    seeds = [weak,initial]+[np.array([k*np.pi/6,j*np.pi/4,c])
                          for k in range(6) for j in range(8) for c in (-.55,0.,.55)]
    angle,p,z,n,nbest,ng,ngbest = objective.optimum(seeds)
    # Extra variance and HC2 residuals for a companion-compatible noise model.
    # Keep the angle fixed for leverage. Its score does not enter the adjustment.
    linked = d['rows'].copy()
    linked[:,1] = d['peer']
    h2,lev = hc2(dict(d,rows=linked),z)
    alt = dict(d,solution=p,diag=z,hc2=h2,leverage=lev)
    free = survey(d,d['y'],keep=0)['states'][0,1+h]
    a = np.linalg.svd(free[AMP].reshape(2,2),compute_uv=False)[0]
    sig = physical(p,h)[0]
    record = dict(variant=variant,host='AB'[h],weak_phase_deg=np.degrees(weak[0])%360,
                  weak_node_deg=np.degrees(weak[1])%360,weak_cosi=weak[2],
                  linear_snr=np.sqrt(strength),phase_deg=np.degrees(angle[0])%360,
                  node_deg=np.degrees(angle[1])%360,cosi=angle[2],
                  free_mj=a/scale(free,TARGET)[h],forced_mj=BENCH,forced_mas=sig,
                  delta_2ll_vs_null=2*(p[LL]-d['solution'][LL]),
                  loss_vs_free=2*(free[LL]-p[LL]),gaia_A=np.sqrt(p[25]),gaia_B=np.sqrt(p[26]),
                  gaia_shared=np.sqrt(p[27]),F814W=np.sqrt(p[28]),F606W=np.sqrt(p[29]),
                  HST_shared=np.sqrt(p[30]),converged=n,matching=nbest,
                  broad_converged=ng,broad_matching=ngbest)
    return d,alt,weak,angle,record


def fit_one(arg):
    variant,h = arg
    d,alt,weak,angle,record = profile(variant,h)
    print(variant,'AB'[h],'forced vs null',round(record['delta_2ll_vs_null'],3),
          'shared jitter',round(record['HST_shared'],4),'weakest linear S/N',
          round(record['linear_snr'],2),flush=True)
    return arg,(d,alt,weak,angle,record)


def draw(arg):
    variant,h,law,case,part = arg
    d,alt,weak,angle,_ = fits[variant,h]
    source = d if case=='weak_axis' else alt
    baseline,signs = noise(source,law,STRESS_STAGE,part,BATCH)
    if source is alt:
        # noise() centres the residual bootstrap on the fitted prediction.
        # Remove that wave exactly once, then inject at the exposure times.
        baseline -= wave(d,h)@alt['solution'][AMP]
    if case=='profile_random':
        g = geometry(STRESS_STAGE,part,BATCH)
    else:
        g = np.tile(np.r_[weak if case=='weak_axis' else angle,0.],(BATCH,1))
    y = Injection(source,g,signs,h,TARGET).add(baseline,BENCH)
    result = survey(d,y,keep=0)
    s = result['states']
    stats = 2*(s[:,1:3,LL]-s[:,0:1,LL])
    if (stats<-1.e-7).any() or not np.isfinite(stats).all():
        raise ValueError('Non-nested target fit')
    return arg,stats


def main():
    global fits
    from multiprocessing import get_context
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--out',type=Path,default=PUBLISH)
    parser.add_argument('--variants',nargs='+',choices=tuple(MODELS),default=list(MODELS))
    parser.add_argument('--count',type=int,default=5000)
    args = parser.parse_args()
    if args.count<0 or args.count%BATCH:
        raise ValueError('Trial count must be a nonnegative multiple of 200')
    args.out.mkdir(parents=True,exist_ok=True)
    workers = int(os.environ.get('SLURM_CPUS_PER_TASK',1))
    args_fit = [(v,h) for v in args.variants for h in (0,1)]
    with ProcessPoolExecutor(min(workers,len(args_fit)),mp_context=get_context('fork')) as pool:
        fits = dict(pool.map(fit_one,args_fit))
    tsv(args.out/'physical.tsv',[r[-1] for r in fits.values()])
    if not args.count:
        return
    cfgs = {}
    calibrations = {}
    for variant in args.variants:
        folder = args.root/variant
        cfgs[variant] = json.loads((folder/'manifest.json').read_text())
        obs = json.loads((folder/'fit.json').read_text())
        for law in LAWS:
            null = load(folder,cfgs[variant],'null',law,-1)
            floor = np.quantile(null['target'],MIN_POWER,method='higher')
            calibrations[variant,law] = max(max(obs['fixed']),floor)
    keys = [(v,h,law,c) for v,h in args_fit for law in LAWS for c in CASES]
    stats = {k:[] for k in keys}
    jobs = [(*k,j) for k in keys for j in range(args.count//BATCH)]
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        for i,(job,score) in enumerate(pool.map(draw,jobs),1):
            stats[job[:-1]].append(score)
            if i%200==0:
                print('Additional exact-period trials',i*BATCH,'of',len(jobs)*BATCH,flush=True)
    rows = []
    for (v,h,law,case),parts in stats.items():
        x = np.concatenate(parts)
        ref = calibrations[v,law]
        k = int((x.max(axis=1)<=ref).sum())
        p,up = assess(k,len(x))
        rows.append(dict(variant=v,host='AB'[h],law=law,case=case,n=len(x),reference=ref,
                         weak=k,p_weak=p,upper95=up,passes=int(up<.05),
                         median=np.median(x.max(axis=1))))
    tsv(args.out/'stress.tsv',rows)
    for case in CASES:
        print('Largest upper bound',case,max(r['upper95'] for r in rows if r['case']==case))


if __name__=='__main__':
    main()
