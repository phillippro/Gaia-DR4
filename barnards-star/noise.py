"""Profile the null RV likelihood with instrument jitter and common exponential noise."""
import sys
from pathlib import Path
from joint import read, np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

A,t,y,e,X = read(sys.argv[1],Path(sys.argv[2]),.12,True,'')
y,e,X = y[len(A):],e[len(A):],X[len(A):,7:]
d = abs(t[:,None]-t)*365.25
for days in [0,100,300,900]:
    K = np.exp(-d/max(days,1))
    def loss(v):
        scale,amp = v
        V = np.diag((scale*e)**2) + amp**2*K
        F = cho_factor(V)
        W = cho_solve(F,X)
        G = X.T@W
        r = y-X@np.linalg.solve(G,W.T@y)
        return np.log(np.diag(F[0])).sum()+.5*(np.linalg.slogdet(G)[1]+r@cho_solve(F,r))
    fit = minimize(loss,[1.,1. if days else 0.],bounds=[(.4,2),(0,5 if days else 0)])
    print(days,fit.x,fit.fun,fit.success)
