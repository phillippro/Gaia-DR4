"""Paired inclination-dependent injections on the 16 observed flags.
A sensitivity test for orientation selection, conditional on the frozen search.
"""
from common import *
from arcs import model_inputs,JUP
from census import project,power,wild
from scipy.stats import qmc
from geometry import AX,normal_nodes,ratio
import time
def signals(o,st,n,seed):
    # Independent nuisance parameters, same orbital phases and noise at each |cos i|.
    pr=qmc.Sobol(7,scramble=True,seed=seed).random_base2(int(np.log2(n)))
    assert len(pr)==n
    l=max(.6,5*st['period_d']/365.25)
    P=l*(40/l)**pr[:,0];e=.85*pr[:,1];m=JUP*.1*800**pr[:,2]
    sg=np.where(pr[:,3]>.5,1.,-1.)
    w,O,M0=2*np.pi*pr[:,4:].T
    M=(2*np.pi*o['t'][:,None]/P+M0+np.pi)%(2*np.pi)-np.pi
    E=M+.85*np.sign(M)*e
    for j in range(8):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-8
    x=np.cos(E)-e;y=np.sqrt(1-e*e)*np.sin(E)
    u=x*np.cos(w)-y*np.sin(w);v=sg*(x*np.sin(w)+y*np.cos(w))
    A=1000/st['dist_pc']*m*(P/(st['star_msun']+m))**(2/3)
    al=o['E'][:,None]/o['s'][:,None];be=o['N'][:,None]/o['s'][:,None]
    return A*u*(al*np.cos(O)+be*np.sin(O)),A*v*(-al*np.sin(O)+be*np.cos(O))
def trial(st,o,crit,seed,n=4096):
    # Cluster-wild residual noise follows the primary injection experiment.
    rng=np.random.default_rng(seed)
    k=power(o,o['z'])[1][0]
    resid=project(o['Q'][k],o['z'])
    s,t=signals(o,st,n,seed);s+=wild(o,rng,n,res=resid)
    s=project(o['q'],s);t=project(o['q'],t)
    B=o['Q'].transpose(0,2,1).reshape(-1,len(o['t']))
    F=(B@s).reshape(-1,4,n);G=(B@t).reshape(-1,4,n)
    aa,bb,cc=[np.einsum('ijk,ijk->ik',x,y) for x,y in [(F,F),(F,G),(G,G)]]
    da,db,dc=[np.einsum('ij,ij->j',x,y) for x,y in [(s,s),(s,t),(t,t)]]
    rows=[]
    for ci in np.arange(21)/20:
        z=(aa+2*ci*bb+ci**2*cc)
        idx=np.argmax(z,axis=0);p=o['per'][idx]
        score=z[idx,np.arange(n)]/(da+2*ci*db+ci**2*dc)
        if ci in (0,.5,1):
            true=power(o,s[:,:50]+ci*t[:,:50])[0]
            assert np.max(abs(true-score[:50]))<1e-9
        yes=(score>crit)&((p<.85)|(p>1.15))
        rows.append(dict(abs_cos_i=ci,n=n,passed=int(yes.sum()),efficiency=yes.mean()))
    return rows
def selection_curve(r,x01,values):
    # Integral of the selection probability over the predicted outer orientation distribution.
    x,w=np.polynomial.legendre.leggauss(128)
    x=x*.5+.5;w=w*.5
    inner,weights=normal_nodes(r['in_i'],r['in_lo'],r['in_hi'],3)
    ri=np.cos(np.deg2rad(inner))
    wt=weights[:,None]*w
    k=np.exp(-2*AX)
    W=ratio(ri[None,:,None],x[None,None,:],k[:,None,None])*wt
    assert max(abs(W.sum((1,2))-1))<.0005
    return (W.sum(1)@np.interp(x,x01,values))
def main():
    start=time.time()
    stars=by(E/'gaia_hosts.csv');rows=[];k=[]
    for j,(h,r,s,o,p,x) in enumerate(model_inputs()):
        if not r['was_primary']:continue
        q=trial(s,o,float(stars[h]['critical_score']),771321+j)
        rows.extend(dict(host=h,**v) for v in q)
        cur=selection_curve(r,col(q,'abs_cos_i'),col(q,'efficiency'))
        k.append(dict(host=h,edge_on=q[0]['efficiency'],face_on=q[-1]['efficiency'],isotropic_mean=np.trapz(col(q,'efficiency'),col(q,'abs_cos_i')),
             vMF5=np.interp(np.log(np.deg2rad(5)),AX,cur),vMF30=np.interp(np.log(np.deg2rad(30)),AX,cur)))
        print(h,round(time.time()-start,1),round(k[-1]['edge_on'],3),round(k[-1]['face_on'],3),flush=True)
    write('orientation_trials.csv',rows);write('orientation_summary.csv',k)
if __name__=='__main__':main()
