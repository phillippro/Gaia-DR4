"""Blind periodicity test in the signed sum, conditional on a frozen projection.

The search function receives only the timing grid, projection and data in
unit noise coordinates. A circular sky template has four linear coefficients.
No injected period, orbit or parent label enters the search or thresholds.
"""
from pathlib import Path
import math,csv,numpy as np
D=Path(__file__).resolve().parents[1]

def transform(rows,project):
    """Chronological two-coordinate data, in microarcseconds. No reordering."""
    m=len(rows);deg=len(project)
    assert m in (12,16) and deg>=4 and len({(v['hd'],v['program'],v['rep']) for v in project})==1
    for i,v in enumerate(project):
        assert v['hd']==rows[0]['hd'] and v['program']==rows[0]['program']
        assert int(v['row'])==i and int(v['df'])==deg and int(v['n_modes'])==2*m-7-deg
        assert float(v['train_cap'])==5. and int(v['season'])==0
    t=np.array([float(v['bmjd'])for v in rows]);assert min(np.diff(t))>0
    x=(t-t.mean())/365.25
    par=np.array([[float(v['zero_'+j])for j in 'en']for v in rows])
    H=np.column_stack([np.kron(np.column_stack([x**j for j in range(3)]),np.eye(2)),par.ravel()])
    Q=np.array([[float(v[f'c{j:02d}'])for j in range(2*m)]for v in project])
    b=np.array([float(v['mean'])for v in project])
    np.testing.assert_allclose(Q@Q.T,np.eye(deg),atol=1.e-10,rtol=0.)
    assert np.max(abs(Q@H))<1.e-9 and np.isfinite(b).all()
    return t,Q,b

def templates(t,Q,over=8):
    a,b=.001,.1
    freq=np.linspace(a,b,math.ceil((b-a)*np.ptp(t)*over)+1)
    phase=(t-t.mean())[None,:]*freq[:,None]*2*np.pi
    X=np.stack([np.cos(phase),np.sin(phase)],axis=2)
    block=np.einsum('fti,ab->ftaib',X,np.eye(2)).reshape(len(freq),len(t)*2,4)
    basis=Q@block
    U,S,_=np.linalg.svd(basis,full_matrices=False)
    # Each frequency is identifiable as a four-dimensional linear fit.
    low=float(np.min(S[:,-1]/S[:,0]))
    assert low>1.e-9,(low,freq[S[:,-1].argmin()])
    grid=np.ascontiguousarray(np.transpose(U,(1,0,2)).reshape(len(Q),-1))
    return freq,grid,basis,low

def peaks(Z,freq,G,batch=256):
    """sqrt improvement, and peak frequency. Z is [independent draw, coordinate]."""
    out=np.empty((2,len(Z)))
    for i in range(0,len(Z),batch):
        r=Z[i:i+batch]
        g=(r@G).reshape(len(r),len(freq),4)
        s=np.einsum('bpi,bpi->bp',g,g)
        j=s.argmax(axis=1)
        out[0,i:i+len(r)]=np.sqrt(s[np.arange(len(j)),j])
        out[1,i:i+len(r)]=freq[j]
    assert np.max(out[0]**2-np.einsum('ij,ij->i',Z,Z))<1.e-6 and np.isfinite(out).all()
    return out

def threshold(z,targets=1):
    # The maximum is taken *before* sorting. Under exchangeability, the next
    # noise maximum is strictly larger with chance at most k/(n+1).
    k=(len(z)+1)//(100*targets)
    assert k>=1
    return np.partition(z,-k)[-k],k

def check_search(t,Q):
    f,G,X,low=templates(t,Q)
    # Dense linear fits on one synthetic vector, including a non-grid signal.
    a=2*np.pi*(t-t.mean())/146.268
    waves=np.array([np.sin(a)+np.cos(a)*.9,.47*np.cos(a)]).T.ravel()
    v=Q@waves
    x,p=peaks(v[None],f,G)
    d=[]
    for H in X:
        fit=H@np.linalg.lstsq(H,v,rcond=None)[0]
        d.append(np.linalg.norm(fit))
    assert p[0]==f[np.argmax(d)] and abs(max(d)-x[0])<1.e-9
    F=G.reshape(len(Q),-1,4).transpose(1,0,2)
    np.testing.assert_allclose(F.transpose(0,2,1)@F,np.broadcast_to(np.eye(4),(len(f),4,4)),atol=1.e-10)
    return float(abs(max(d)-x[0])),low

