"""Chronological velocity constraints for LP 312-49 and its calibration checks.

Work in km/s. The two absolute velocity zero points are free unless a
specific weak prior on their difference is requested. Retain all observed
midtimes. Averaging the whole night would lose the short-period test.
"""
from select_list import *
import numpy as np
import sys,glob
from collections import defaultdict
from scipy.linalg import cho_factor,cho_solve
NS=P/'nirspec'
SS=NS/'shifts'
TIME=NS/'velocity'
def names(k):return 'teststar'if k=='compB'else 'science'
def values(k,rule='main'):
    # split: fix the width for each epoch to a representative grid choice
    # as a diagnostic. Shape and movement are inferred from the same data.
    if rule=='split' and k!='w12B':rule='main'
    if rule=='split':
        return [r for u,v in [('rotate12','N'),('rotate22','M')] for r in values(k,u) if r['setting'][0]==v]
    if rule in ('early','late','nodA','nodB','strong','drop6','drop7','drop8'):
        d=values(k,'main')
        if rule.startswith('nod'):return [r for r in d if r['setting'][1]==rule[-1]]
        if rule.startswith('drop'):return [r for r in d if r['j']!=rule[-1]]
        if k!='w12B':return d
        if rule=='strong':return [r for r in d if float(r['quality'])>=9.]
        v={'N':20,'M':46}
        return [r for r in d if (int(r['i'])<v[r['setting'][0]])==(rule=='early')]
    a=rd(SS/(names(k)+'_test_'+rule+'.csv'))
    return [r for r in a if r['m']==k and float(r['quality'])>=2.5]
def cv0(j,err,i,nod,pair,block,slit,noisetag='std'):
    # Gaussian measurement and residual calibration terms. The more
    # conservative branch doubles all visit-scale terms. The separate
    # night-to-night floor is handled explicitly downstream.
    same=lambda a:np.equal.outer(a,a)
    obs=np.diag((1.15*err)**2+.24**2)
    s=.55 if noisetag=='quiet'else 2. if noisetag=='noisy' else 1.
    obs+=s*s*(.35**2*same(i)+.19**2*same(pair)+.22**2*same(nod))
    # A single residual wavelength stretch coupled to slit position.
    obs+=s*s*(.11**2*np.outer(slit,slit)*same(block))
    obs+=1.25**2*same(j)+.42**2*same(j)*same(block)
    return obs
def diag_time(t,m):
    x=np.ones((len(t),1))
    if max(m)>0:x=np.c_[x,m]
    z=[]
    for k in np.unique(m):
        q=(m==k)
        if q.sum()<2:continue
        r=t[q]
        z.append(q*(t-.5*(min(r)+max(r)))*24.)
    return np.column_stack([x]+z)
def gls(y,C,x):
    i=cho_solve(cho_factor(C),x);B=np.linalg.inv(x.T@i)
    z=B@(i.T@y)
    e=y-x@z
    return z,B,e@np.linalg.solve(C,e)
class Star:
    def __init__(self,k,rule='main',noise='std'):
        d=values(k,rule)
        ix=np.array([int(r['i'])for r in d]);x=np.unique(ix)
        assert len(x)
        exp=(ix[:,None]==x).astype(float)
        y,j,t,s,e=np.array([[float(r[v])for v in ('rv','j','bjd','slit','err')]for r in d]).T
        nod=np.array([r['setting']for r in d])
        m=np.array([int(v[0]=='M')for v in nod])
        assert k=='w04B'or len(set(m))==2
        C=cv0(j,e,ix,nod,ix//2,m,s,noise)
        beta,V,chi=gls(y,C,exp)
        obs=np.unique(ix,return_index=True)[1]
        g=m[obs];time=t[obs]
        Q=diag_time(time,g)
        b,T,chi2=gls(beta,V,Q)
        z0,Z0,z1=gls(y,C,exp@Q)
        assert np.allclose(z0,b)and np.allclose(T,Z0)
        assert abs(z1-chi2-chi)<2.e-7
        self.cov=V;self.y=beta;self.i=x;self.t=time;self.m=g
        self.slit=s[obs];self.nod=nod[obs];self.nobs=len(y)
        self.rows=[]
        for i,ii in enumerate(x):
            self.rows.append(dict(key=k,rule=rule,noise=noise,i=int(ii),setting=nod[obs][i],
                norder=int(exp[:,i].sum()),bjd=time[i],rv=beta[i],sigma=np.sqrt(V[i,i]),slit=s[obs][i]))
        self.night=dict(key=k,rule=rule,noise=noise,norderv=len(ix),epochs=len(x),n1=sum(g==0),n2=sum(g>0),first=min(time),last=max(time),
              chi_orders=chi,dof_orders=len(ix)-len(x),chi=chi2,dof=len(x)-len(b),rv0=b[0],se0=np.sqrt(T[0,0]))
        if max(g)>0:
            self.night.update(rv1=b[0]+b[1],se1=np.sqrt(T[:2,:2].sum()),delta=b[1],se=np.sqrt(T[1,1]))
            q,Q1,chi1=gls(beta,V,Q[:,:2])
            self.night.update(offset=q[1],offset_se=np.sqrt(Q1[1,1]),slope_gain=chi1-chi2)
        if Q.shape[1]==4:
            self.night.update(slope0=b[2],s0=np.sqrt(T[2,2]),slope1=b[3],s1=np.sqrt(T[3,3]))
        if k=='w04B'and Q.shape[1]==2:self.night.update(slope0=b[1],s0=np.sqrt(T[1,1]))
def save0(f,rows):save(f,rows,list(dict.fromkeys(k for r in rows for k in r)))
def series():
    TIME.mkdir(exist_ok=True)
    rules=[p.name[len('science_test_'):-4]for p in sorted(SS.glob('science_test_*.csv'))]
    extra=['split','strong','early','late','nodA','nodB','drop6','drop7','drop8']
    table=[];visits=[]
    for k in ('w12A','w12B','compB','w04B'):
        for op in rules+extra:
            if k!='w12B'and op in ('split','early','late','strong'):continue
            for noise in ('std','quiet','noisy') if op in ('main','split')else ('std',):
                try:t=Star(k,op,noise)
                except AssertionError:
                    if op.startswith('rotate')and int(op[6:])>=33:continue
                    raise
                if op in ('main','split'):print(k,op,t.night,flush=True)
                table.append(t.night)
                if op in ('main','split')and noise=='std':visits+=t.rows
    save0(TIME/'series.csv',table);save0(TIME/'visits.csv',visits)
    cases=[]
    for label in ('zero','broad','shift','clear'):
        z=[r for p in sorted(SS.glob('recover_'+label+'_*.csv'))for r in rd(p)]
        assert len(set((r['seed'],r['draw'])for r in z))==len(z)==288
        d=np.array([float(r['measured'])-float(r['dv'])for r in z])
        cases.append(dict(injection=label,offset=float(z[0]['dv']),n=len(d),bias=np.mean(d),std=np.std(d,ddof=1),
            q05=np.percentile(d,5.),q95=np.percentile(d,95.),max_error=max(abs(d)),errors_1=np.sum(abs(d)>1.)))
    save0(TIME/'test.csv',cases)
if __name__=='__main__':series()
