"""Conditional consistency of one circular orbit across sky motion and the independent RVs.

The maximum *possible* gain is bounded by fitting all four proper-motion
components exactly and taking the best RV-only sinusoid. Under the null,
an actual fit at even a single candidate period gives a lower bound on the
full maximum. This avoids claiming a precise orbit from an unresolved signal.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from catalog import OUT,WORK,save
from local_rv import prepare,project,PERIODS,N
from field_fit import matrix
from motion import AU

def directions(i_step,node_step):
    inc=np.deg2rad(np.arange(0,180.01,i_step))
    node=np.deg2rad(np.arange(0,360,node_step))
    i,w=np.meshgrid(inc,node,indexing='ij')
    # At either pole a change in node is redundant with orbital phase.
    nondup=((i>0)&(i<np.pi))|(w==0)
    i,w=i[nondup],w[nondup]
    c,s=np.cos(w),np.sin(w)
    u,h=np.cos(i),np.sin(i)
    # Columns multiply a*cos(phi) and a*sin(phi). Z is positive away from observer.
    D=np.zeros((len(i),6,2))
    D[:,:,0]=np.column_stack([c,s,-s*u,c*u,h,np.zeros(len(h))])
    D[:,:,1]=np.column_stack([-s*u,c*u,-c,-s,np.zeros(len(h)),-h])
    return D


def roots(cov):
    # Same orthonormal convention as the RV period search (q.T y = root @ beta).
    return np.linalg.cholesky(np.linalg.inv(cov)).swapaxes(-1,-2)


def read_matrix(out,key):
    d=pd.read_csv(out/'window_matrices.tsv',sep='\t')
    a=d[d['case']==key]
    np.testing.assert_allclose(a.years.values,PERIODS,atol=1.e-9,rtol=0)
    return a.iloc[:,2:].to_numpy().reshape(-1,4,4)


def design_matrix(A,F,P,parallax):
    z=np.zeros((len(P),6,4+2))
    z[:,:4,:4]=A
    z[:,4:,4:]=F*(2*np.pi*AU*1000/(P*parallax))[:,None,None]
    return z


def modes(out):
    d=pd.read_csv(out/'frame_acceleration.tsv',sep='\t')
    field=d[d['case']=='preferred']
    x,c=matrix(field)
    main=(x[0],c[0])
    d=pd.read_csv(out/'residual_cov.tsv',sep='\t').query('release=="DR4"')
    a={'field':main}
    for k in ['Hip2','Hip1','legacy_floor']:
        r,v=matrix(d[d.scenario==k])
        a[k]=r[0],v[0]
    a['field_formal']=x[0],a['Hip2'][1]
    a['all_Hip2_scans']=main
    a['formal_CCD_weights']=main
    z=pd.read_csv(out/'mission_perspective.tsv',sep='\t').query(
        'hip=="as_published" & weights=="visit" & colour==False').iloc[0]
    q=x[0].copy()
    q[2:]+=z[['east','north']].to_numpy(float)-a['Hip2'][0][2:]
    a['field_window_adjusted']=q,c[0]
    return a


def simulated_peaks(q):
    # Sample all periods together. This retains the observed RV sampling aliases.
    bank=q.transpose(1,0,2).reshape(q.shape[1],-1)
    w,v=np.linalg.eigh(bank.T@bank)
    keep=w>1.e-11
    l=np.sqrt(w[keep,None])*v[:,keep].T
    np.testing.assert_allclose(l.T@l,bank.T@bank,atol=1.e-8)
    rng=np.random.default_rng(810275)
    proj=(rng.standard_normal((N,len(l)))@l).reshape(N,len(PERIODS),2)
    best=(proj**2).sum(2).argmax(1)
    y=np.column_stack([rng.standard_normal((N,4)),proj[np.arange(N),best]])
    return best,y,proj


def best_phases(M,D,y):
    # Orthogonalize two columns in six-dimensional error-normalized coordinates.
    B=M@D
    q=np.linalg.qr(B)[0]
    w=y@q.transpose(1,0,2).reshape(6,-1)
    return np.square(w).reshape(len(y),len(D),2).sum(2).max(1)


def check_grid(matrices,angles,noise_pm,noise_rv,threshold,known_above):
    """Exact threshold crossings on the fixed grid using a saturated upper bound."""
    power=(noise_rv**2).sum(2)+np.sum(noise_pm**2,axis=1)[:,None]
    above=known_above.copy()
    # Screen the periods with the most possible crossings first. The sum
    # of the six squared coefficients bounds every two-column projection.
    order=np.argsort((power>=threshold).sum(0))[::-1]
    for j in order:
        use=np.flatnonzero((power[:,j]>=threshold-1.e-10)&~above)
        if len(use)==0: continue
        z=np.column_stack([noise_pm[use],noise_rv[use,j]])
        q=np.linalg.qr(matrices[j]@angles)[0].transpose(1,0,2).reshape(6,-1)
        for start in range(0,len(use),160):
            sl=slice(start,start+160)
            w=z[sl]@q
            above[use[sl]]=(np.square(w[:,0::2])+np.square(w[:,1::2])).max(1)>=threshold
    return above


def compare_joint(rv_path,out=OUT,dest=WORK/'rv_long'):
    dest.mkdir(exist_ok=True,parents=True)
    z,g,_,_=prepare(rv_path,'primary','OU_activity',True)
    power,b,c,q=project(z,g,True,'common')
    F=roots(c)
    v=(F@b[:,:,None])[:,:,0]
    np.testing.assert_allclose(np.sum(v**2,1),power,rtol=1.e-7)
    best,Y,proj=simulated_peaks(q)
    D=directions(5,5)
    small=directions(15,30)
    plx=pd.read_csv(out/'solutions.tsv',sep='\t').set_index('label').loc['DR4','plx']
    rows,spectrum=[],[]
    for case,(pm,cv) in modes(out).items():
        key={'Hip1':'Hip1','all_Hip2_scans':'Hip2_all','formal_CCD_weights':'Gaia_weighted'}.get(case,'Hip2')
        R=read_matrix(out,key)
        T=roots(cv)
        M=design_matrix(T@R,F,PERIODS,plx)
        obs=np.column_stack([np.broadcast_to(T@pm,(len(PERIODS),4)),v])
        qpm=(T@pm)@(T@pm)
        limit=qpm+max(power)
        gain=np.array([best_phases(m,D,x[None])[0] for m,x in zip(M,obs)])
        if np.any(gain>power+qpm+1.e-7): raise ValueError('Shared improvement exceeds independent bound')
        # Optimizing the two phase coefficients separately for each trial allows
        # arbitrary nonnegative amplitude and orbital phase.
        lower=np.zeros(N)
        for j in np.unique(best):
            use=best==j
            lower[use]=best_phases(M[j],small,Y[use])
        upper=(Y**2).sum(1)
        if np.any(lower>upper+1.e-7): raise ValueError('Null lower bound error')
        x=int(sum(lower>=limit))
        hi=int(sum(upper>=max(gain)))
        # The reduced angular grid is contained in the fine grid. All those
        # nulls exceeding the saturated observed bound are certified hits.
        if case in ('field','Hip2','Hip1','legacy_floor','field_formal'):
            hit=check_grid(M,D,Y[:,:4],proj,max(gain),lower>=limit)
            count=int(hit.sum())
            if not x<=count<=hi: raise ValueError('Unexpected number of exceedances')
            fp=(count+1)/(N+1)
        else:
            count=fp=np.nan
        rows.append(dict(case=case,grid_count=count,grid_p=fp,astrometry_cap=qpm,rv_cap=max(power),total_cap=limit,
                        best_grid_period=PERIODS[gain.argmax()],grid_gain=max(gain),
                        n=N,lower_count=x,upper_count=hi,p_lower=(x+1)/(N+1),p_upper=(hi+1)/(N+1)))
        spectrum.extend(dict(case=case,period=P,coherent_gain=imp,independent_cap=p+qpm,rv=p)
                        for P,imp,p in zip(PERIODS,gain,power))
        if case=='field':
            save(dest,'joint_null',dict(exceeds=hit,best_days=PERIODS[best]*365.25,lower=lower,upper=upper))
        print(case,rows[-1],flush=True)
    save(dest,'joint',rows)
    save(dest,'joint_spectra',spectrum)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('rv_path',type=Path)
    p.add_argument('--results',type=Path,default=OUT)
    p.add_argument('--out',type=Path,default=WORK/'rv_long')
    a=p.parse_args()
    compare_joint(a.rv_path,a.results,a.out)
