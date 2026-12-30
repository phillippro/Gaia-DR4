"""Whitening and local scale for the computational proposal. No refit prior is added."""
from joint import *
from scipy.optimize import least_squares
import csv
def reference_noise(m):
    s=m.standard.copy()
    s[0]={'4747':.70,'206893':.047,'984':.08,'72946':.04,'190406':.07}.get(m.k,.06)
    s[1]={'984':2.6,'182488':3.}.get(m.k,.85)
    s[6:]=np.maximum(.4*m.d['jprior'],m.d['j0'])
    return s
def problem(m,s):
    W,ld=m.whiten(s)
    def resid(x):
        try:r=m.predict(x)[0]-m.y
        except ValueError:return np.full(len(W)+1,1.e5)
        return np.r_[W@r,(x[-4 if m.known else -3]-m.d['ma'])/m.d['sma']]
    return W,resid
def tangent(m,x,resid):
    # Numerical differentiation is only used for proposal generation and screening.
    step=np.maximum(abs(x),1.)*1.e-6
    return np.array([(resid(x+e)-resid(x-e))/(2*h) for h,e in zip(step,np.diag(step))]).T
def design(m):
    W,resid=problem(m,reference_noise(m))
    opt=least_squares(resid,m.w0,x_scale='jac',method='trf',ftol=1.e-10,xtol=1.e-10,max_nfev=400)
    x=opt.x
    A=tangent(m,x,resid)
    Q,R=np.linalg.qr(A)
    # The row scale is shared for simulations and only used as a proposal for nested sampling.
    C=np.linalg.inv(A.T@A)
    L=np.linalg.cholesky(C)
    return x,L,W,Q,opt.cost*2,opt.success
if __name__=='__main__':
    for k in IDS:
        m=Model(k);x,L,W,Q,c,ok=design(m)
        print(k,ok,'chi2',round(c,3),'center',np.round(x,4),'std',np.round(np.linalg.norm(L,axis=1),5),flush=True)

