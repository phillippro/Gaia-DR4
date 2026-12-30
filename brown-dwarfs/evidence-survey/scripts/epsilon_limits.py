"""Allow a second, arbitrary circular displacement on the other brown dwarf.
Use measured Gaia scans of each body, the separate depth-broadened parallax
constraint of the distant primary and 101 image coordinates for the full case.
"""
import sys,os
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.linalg import solve_triangular
import host_linear as l
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'indi'))
import model as im
import csv
D=Path(__file__).resolve().parents[1]
cases=['legacy','main','full','weighted','published','double','withoutA','Gaia','omitNaco','plates','noabs']
def prepare(case):
    src={'legacy':'legacy','main':'full','full':'full','weighted':'weighted','published':'base',
         'double':'full','withoutA':'withoutA','Gaia':'gaia','omitNaco':'full','plates':'plates','noabs':'full'}[case]
    d=im.data(src)
    if case=='omitNaco':d=d[d[:,7]!=2]
    # Use the same fitted nuisance noise scales for the sensitivity cases,
    # with a fixed-0.5 mas shared term control to match the earlier work.
    with (D/'results'/'indi_binary.csv').open()as fp:
        r,=[r for r in csv.DictReader(fp)if r['case']=='full' and r['model']=='0']
    j=[float(r[k+'50'])for k in ('j_a','j_b','shared','j_naco')]
    if case in ('legacy','full'):j=[0.,0.,.5,0.]
    C=im.errors(d,j)
    sel=(d[:,7]==2)|(d[:,7]==3)
    if case=='double':
        a=np.where(sel,2.,1.)
        C=C*np.outer(a,a)
    L=np.linalg.cholesky(C);W=solve_triangular(L,np.eye(len(L)),lower=True)
    def matrix(x):
        H,y=im.design(d,x,0)
        if case=='legacy':H[:,7:]/=d[:,9:10]
        return H
    y=d[:,3]
    def fit(ex=None,z=None,init=im.p0):
        u=W@(y if z is None else y-z)
        def res(x,coef=False):
            X=W@matrix(x)
            if ex is not None:X=np.column_stack([X,W@ex])
            b=np.linalg.lstsq(X,u,rcond=None)[0]
            return b if coef else u-X@b
        result=least_squares(res,init,bounds=(im.lo,im.hi),xtol=1.e-11,ftol=1.e-11,max_nfev=250)
        assert result.success
        return result.x,res(result.x,True),result.fun@result.fun
    x,b,chi=fit()
    p,q=np.exp(x[0]),np.exp(x[3]);plx=b[6]
    axis=np.linalg.norm(b[7:].reshape(2,2),ord=2)
    mass=(axis/plx)**3/p**2*l.J
    ma,mb=mass/(1.+q),mass*q/(1.+q)
    if case=='legacy':
        np.testing.assert_allclose([p,q,plx,chi+float(im.read('primary')[0]['chi'])],
               [11.02128539617023,.7914217051874952,274.79587525216715,208.62913116767157],rtol=0,atol=1.e-4)
    H=matrix(x)
    J=np.column_stack([(matrix(x+e)-matrix(x-e))@b/(2.e-6)for e in 1.e-6*np.eye(len(x))])
    keep=(d[:,7]>=2)if case=='noabs' else None
    V,res,desc=l.whiten(np.c_[J,H],C,y-H@b,keep)
    if case!='noabs':assert abs(res@res-chi)<1.e-4
    def signal(host,period):
        t,u,v,_,_,_,_,side,w,z,_,_=d.T
        r=(side==host).astype(float)+(1. if host else -1.)*sel
        if case!='legacy':r*=z
        return l.sky(t,period,u*r,v*r,w)
    def test(A,B,sup):
        chi1=fit(B if A is None else np.c_[A,B],init=x)[2]
        chi2=fit(A,B@sup[1],init=x)[2]
        return chi2-chi1
    return dict(case=case,**desc,ma=ma,mb=mb,plx=plx,years=p,axis=axis,chi=chi,
                Ba=int(sum(d[:,7]==0)),Bb=int(sum(d[:,7]==1)),images=int(sel.sum()),
                jitter_a=j[0],jitter_b=j[1],shared=j[2],jitter_naco=j[3]),V,res,signal,test,d[:,0]

def run(case,quick):
    info,V,r,wave,refit,t=prepare(case)
    periods=np.array([100.])if quick else np.unique(np.r_[l.P[l.P<=180.],15.,40.,73.,90.,110.,120.,150.,180.])
    grid=l.competitor_grid(t,periods)
    rows=[];series=[]
    for i,host in enumerate(('Ba','Bb')):
        other=1-i
        mass=info['ma']if not i else info['mb']
        if not quick and case not in ('noabs',):U=l.bank(V,lambda p:wave(other,p),grid)
        for p in periods:
            k=l.scale(mass,info['plx'],p)
            B=wave(i,p)[0];A=wave(other,p)[0]
            vb=V@B
            z=dict(**info,host=host,period=p,k=k)
            for tag,sig in [('absent',None),('same',A)]:
                w,edge=l.fixed(vb,r,k,None if sig is None else V@sig)
                q=dict(**z,other=tag,**w)
                if case=='noabs'and sig is not None:assert q['rank']==0
                if case!='noabs' and (p in (54.7,100.,171.4) or case=='main'):
                    q['edge_delta']=refit(sig,B,edge)
                    q['edge_error']=q['edge_delta']-l.LEVEL
                rows.append(q)
            if not quick and case!='noabs':
                sweep=l.envelope(vb,r,U,grid,k)
                assert sweep['resolved']==1 and sweep['envelope_mj']>=rows[-1]['lower_mj']*(1.-1.e-6)
                other_star=wave(other,sweep['worst'])[0]
                cmp,edge=l.fixed(vb,r,k,V@other_star)
                top=cmp['upper_mj']
                assert abs(top/sweep['envelope_mj']-1)<.002
                s=dict(**z,**sweep,direct_top=top,union_mj=max(rows[-2]['upper_mj'],sweep['envelope_mj']))
                if p==100. or case=='main':
                    s['edge_delta']=refit(other_star,B,edge);s['edge_error']=s['edge_delta']-l.LEVEL
                series.append(s)
            if p==100.:print(case,host,info['base'],info['ma'],info['mb'],[q.get('upper_mj')for q in rows[-2:]],flush=True)
    tag='probeindi_'if quick else 'indi_'
    l.emit(tag+case+'_fits',rows)
    if series:l.emit(tag+case+'_all',series)
if __name__=='__main__':
    run(cases[int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))],sys.argv[1]=='check')
