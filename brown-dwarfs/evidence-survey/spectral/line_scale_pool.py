"""Combine differential velocities in spectrum bands. The primary diagnostic
is the difference v1-v2. A rigid velocity shift and scalar registration
vanish separately on each date and in each spectral order, even for a
different combination of available pixels. The two fitted parts are
correlated. Include their covariance throughout.
"""
import numpy as np
from collections import defaultdict
from pathlib import Path
from scipy.linalg import helmert,block_diag
import basis_gls as bg
H=Path(__file__).resolve().parent/'profiles'
def center(a,g):
    y=a.copy()
    for i in np.unique(g):y[g==i]-=np.mean(a[g==i],axis=0)
    return y
def onehot(x):return np.eye(len(np.unique(x)))[np.unique(x,return_inverse=True)[1]]
def col(a,k):return np.array([float(s[k]) for s in a])
def corr(a,b):return np.corrcoef(a,b)[0,1]
def calc(p,t,season,velocity,shapes):
    ix=col(p,'ix').astype(int);h=col(p,'h').astype(int)
    if len(np.unique(ix))!=len(t):return
    pos=np.searchsorted(t,ix)
    X=onehot(ix)
    Q=np.hstack([np.eye(len(t))[:,season==k]@helmert(np.sum(season==k)).T for k in np.unique(season)])
    Z=onehot(h+season[pos]*100)
    A=np.column_stack([X@Q,Z])
    if len(A)<A.shape[1]+10 or np.linalg.matrix_rank(A)!=A.shape[1]:return
    u=Q.shape[1]
    # Scalar common shifts cancel exactly before fitting any offsets.
    dv=col(p,'v1')-col(p,'v2');s2=col(p,'c11')+col(p,'c22')-2*col(p,'c12')
    W=A.T/s2;N=np.linalg.inv(W@A);L=Q@N[:u]@W;C=Q@N[:u,:u]@Q.T
    z=L@dv;var=np.sqrt(np.diag(C));chi=(Q.T@z)@np.linalg.solve(N[:u,:u],Q.T@z)
    ident=Q@Q.T
    assert np.max(abs(L@X-ident))<1.e-6
    flux=L@np.diag(col(p,'gain1')-col(p,'gain2'))@X
    odd=L@np.diag(col(p,'odd1')-col(p,'odd2'))@X
    bias=flux@velocity
    # The same aggregation applied to both parts separately preserves
    # their contrast with no reference to the source velocity or profile.
    rise=L@col(p,'v1');fall=L@col(p,'v2');rigid=L@col(p,'v0')
    assert max(abs(z-rise+fall))<1.e-6
    obs=center(velocity,season);ref=center(shapes,season)
    # Jackknife versus order plus sensitivity to one deleted night.
    remove=[]
    for a in np.unique(h//3):
        m=h//3!=a
        b=A[m];keep=(abs(b)>1.e-11).any(axis=0);b=b[:,keep]
        if not keep[:u].all() or np.linalg.matrix_rank(b)<b.shape[1]:continue
        N0=b.T/s2[m]
        w=Q@np.linalg.solve(N0@b,N0@dv[m])[:u]
        remove.append(corr(w,obs))
    loss=[corr(np.delete(z,j),np.delete(obs,j)) for j in range(len(z))]
    out=dict(n=len(p),segments=len(set(h)),dates=len(t),dof=u,chi2=chi,
           rms=np.std(z),med_err=np.median(var),std_1=np.std(rise),std_2=np.std(fall),std_0=np.std(rigid),
           r0=corr(z,rigid),r_standard=corr(z,obs),r_odd=corr(z,ref),r_injected=corr(z,odd@shapes),
           r_rigid=corr(rigid,obs),r_1=corr(rise,obs),r_2=corr(fall,obs),
           slope_z=z@obs/(obs@obs),slope1=rise@obs/(obs@obs),slope2=fall@obs/(obs@obs),
           slope0=rigid@obs/(obs@obs),slope_odd=z@ref/(ref@ref),
           min_order=min(remove,default=np.nan),max_order=max(remove,default=np.nan),
           min_drop=min(loss),max_drop=max(loss),max_bias=max(abs(bias)),rms_bias=np.std(bias),
           mean_odd=np.trace(odd)/u,rms_odd=np.std(odd@shapes),max_err=max(col(p,'numerical')))
    visits=[dict(ix=k,delta=z[j],sd=var[j],v1=rise[j],v2=fall[j],v0=rigid[j],
             bias=bias[j],model_odd=(odd@shapes)[j]) for j,k in enumerate(t)]
    return out,visits
def main():
    g=bg.read(H/'night.csv')
    y=col([r for r in g if r['name']=='standard'],'velocity')/1000.
    t=col([r for r in g if r['name']=='standard'],'ix').astype(int)
    b=bg.read(H/'profile.csv');s=col([r for r in b if r['name']=='d50_s075' and r['term']=='odd5.0'],'value')
    # Read diagnostic inputs only here, after all segment velocities are fixed.
    info=bg.read(H.parent/'epochs.csv');season=np.array([int(info[k]['season']) for k in t])
    groups=defaultdict(list);obs=sorted(H.glob('widths_??.csv'))
    assert len(obs)==15
    for f in obs:
        for a in bg.read(f):
            groups[a['template'],a['cut'],a['key']].append(a)
    sums=[];visits=[]
    for (temp,cut,key),data in groups.items():
        for name,ok in [('all',lambda h:True),('long',lambda h:h<9),('short',lambda h:h>=9)]:
            for ref in (['season'] if temp=='held' else ['season','global']):
                p=[a for a in data if ok(int(a['h']))]
                r=calc(p,t,season if ref=='season' else season*0,y,s)
                if not r:continue
                meta=dict(template=temp,cut=cut,key=key,subset=name,centering=ref)
                sums.append(dict(**meta,**r[0]))
                if name=='all' and temp in ['held','model']:
                    visits.extend(dict(**meta,**v) for v in r[1])
    for r in sums:
        if r['key'] in ['smooth5','fourier050','core6'] and r['subset']=='all' and r['centering']=='season':
            print(r['template'],r['cut'],r['key'],*[round(r[k],3) for k in ('chi2','r_standard','r_odd','slope1','slope2','max_bias')],flush=True)
    bg.save(H/'scale_summary.csv',sums);bg.save(H/'scale_dates.csv',visits)
if __name__=='__main__':main()
