"""A continuous upper bound on possible sky improvement for dark satellites.

At a fixed period the maximum is taken over all 2D orbital projections
by the nuclear norm identity. Account for every gap in the search over
eccentricity, phase, and frequency with explicit derivative bounds.
Works with new Gaia pairs or the original paired sample in separate runs.
"""
import sys,os
from pathlib import Path
if len(sys.argv)>1 and sys.argv[1]=='paired':
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'paired'))
    import geometry as geo
    import likelihood as ll
    sample='paired'
else:
    from inject import geo,ll
    sample='extended'
import numpy as np
from scipy.stats import qmc
def norm_grid(t,L,f,radius,ne,na):
    """Bound the scalar projection per unit angular semi-major axis."""
    em=.8*(np.arange(ne)+.5)/ne
    ph=(np.arange(na)+.5)*2.*np.pi/na
    M=(ph[:,None]+2*np.pi*(f*t[None,:]) + np.pi)%(2*np.pi)-np.pi
    bounds=[];exact=[]
    leverage=np.linalg.norm(L,axis=0)
    dur=abs(t)@leverage
    for i in range(0,ne,10):
        e=em[i:i+10,None,None]
        E=M+e*.85*np.sign(np.sin(M))
        for _ in range(11):
            d=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
            E-=d
            if np.max(abs(d))<2.e-13:break
        assert np.max(abs(E-e*np.sin(E)-M))<2.e-10
        C=np.cos(E)@L.T;S=(np.sin(E)*np.sqrt(1.-e*e))@L.T
        # Singular values s,t satisfy (s+t)^2=F^2+2 |det|.
        a,b=C.transpose(2,0,1);c,d=S.transpose(2,0,1)
        power=np.sqrt(a*a+b*b+c*c+d*d+2.*abs(a*d-b*c))
        i0=np.argmax(power);u=np.unravel_index(i0,power.shape)
        mat=np.stack([C[u],S[u]])
        np.testing.assert_allclose(np.linalg.svd(mat,compute_uv=False).sum(),power.max(),atol=1.e-9,rtol=1.e-9)
        # For z=(cos E,sqrt(1-e^2) sin E), the speed wrt mean
        # anomaly is sqrt((1+e cos E)/(1-e cos E)). Since E_e is
        # sin(E) E_M, use that bound plus e/sqrt(1-e^2). The offset
        # -e is annihilated by the two fitted position columns.
        top=e[:,0,0]+.4/ne
        speed=np.sqrt((1.+top)/(1.-top))
        ecc=speed+top/np.sqrt(1.-top*top)
        rem=leverage.sum()*(speed*np.pi/na+ecc*.4/ne)+2*np.pi*radius*speed*dur
        exact.append(power.max())
        bounds.append((power.max(axis=1)+rem).max())
    return max(exact),max(bounds)
def interpolated(t,L,f,half,ne,na,n):
    """Enclose the entire frequency, phase and eccentricity cell.

    Use tensor-product linear interpolation. Its weights are non-negative
    and sum to one. A convex norm of the interpolant is bounded by its
    largest value at a vertex. Control the remainder of each of the three
    1D interpolations by h^2 max|z''|/8, including the periodic phase seam.
    """
    leverage=np.linalg.norm(L,axis=0);t2=leverage@(t*t)
    he=.8/ne;hm=2*np.pi/na;hf=2*half/n
    es=np.linspace(0.,.8,ne+1);top=es[1:]
    beta=np.sqrt(1.-top*top);d=1.-top
    # z=(cos E, beta sin E), D=1-e cos E. Kepler acceleration
    # z_MM=-(z-(e,0))/D^3 and |z-(e,0)|=D.
    mm=1./(d*d)
    # |E_e|=|sin E|/D<=1/beta. Differentiating D E_e=sin E
    # gives D E_ee = 2 cos E E_e - e sin E E_e^2.
    ee=(1.+2.*top)/beta**2+(2./beta+top/beta**2)/d+1./beta**3
    err=((mm*hm*hm+ee*he*he)*leverage.sum()+mm*(2*np.pi*hf)**2*t2)/8.
    vv=[]
    for v in np.linspace(f-half,f+half,n+1):
        th=(np.arange(na)*hm)[:,None]+2.*np.pi*v*t[None,:]
        M=(th+np.pi)%(2*np.pi)-np.pi
        z=[]
        for j in range(0,ne+1,9):
            e=es[j:j+9,None,None]
            E=M+.85*e*np.sign(np.sin(M))
            for _ in range(12):
                step=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
                E-=step
                if np.max(abs(step))<2.e-13:break
            assert np.max(abs(E-e*np.sin(E)-M))<2.e-11
            a,b=(np.cos(E)@L.T).transpose(2,0,1)
            c,g=((np.sqrt(1.-e*e)*np.sin(E))@L.T).transpose(2,0,1)
            U=np.sqrt(a*a+b*b+c*c+g*g+2.*abs(a*g-b*c))
            z.append(U.max(axis=1))
        vv.append(np.concatenate(z))
    vals=np.asarray(vv);high=np.maximum(vals[1:],vals[:-1])
    discrete=high.max(axis=1)
    up=(np.maximum(high[:,1:],high[:,:-1])+err).max(axis=1)
    return discrete,up
def bound(a,r,n=12,ne=40,na=128,quadratic=False):
    P=float(r['period']);f=1./P
    b=int(r['body']=='B');h=a.masks[b];u=a.u[h];v=a.v[h];t=a.t[h]
    t=t-(t.min()+t.max())/2.
    H=a.H[:,h];d=a.y;R=H.T@d;chi=d@d
    x=np.array([u,v]);L=x*R
    # Invariance to the constant eccentric offset, checked in both axes.
    leak=np.linalg.norm(L.sum(axis=1))
    assert leak<1.e-5 and np.max(abs(H@x.T))<1.e-6
    lev=np.sum(np.linalg.norm(L,axis=0))
    mass=a.MB if b else a.MA
    scale=lambda f:a.pi*((mass/ll.J)/(f*ll.Y)**2)**(1./3.)
    gain=float(r['delta'])
    assert gain<chi+1.e-6
    assert np.isclose(.1*scale(f),float(r['maximum_alpha']))
    root=chi-np.sqrt(max(0.,chi*(chi-gain)))
    row={k:r[k] for k in ('key','setting','body','source','period','pi','m_host_Mj','alpha','delta',
                          'q_circular','maximum_alpha','q_lower_gain','maximum_gain')}
    row.update(sample=sample,n_a=na,n_e=ne,n_f=n,chi=chi,leak=leak)
    # 1/2 independent frequency in either direction, wider than a
    # single periodogram grid cell. Use the larger orbit at the lower
    # frequency in each subinterval.
    half=.5/np.ptp(t)
    assert f>half
    row.update(Plo=1./(f+half),Phi=1./(f-half))
    for label,z,tau in [('point',[f],0.),('interval',f+np.linspace(-1.+1./n,1.-1./n,n)*half,half/n)]:
        top=0.;grid=0.;gap=0.
        verts=interpolated(t,L,f,half if label=='interval' else 0.,ne,na,len(z)) if quadratic else None
        for j,c in enumerate(z):
            if verts is None:g,w=norm_grid(t,L,c,tau,ne,na)
            else:g,w=verts[0][j],verts[1][j]
            small=max(0.,min(w,lev))+.8*leak+1.e-9
            top=max(top,small*scale(c-tau));grid=max(grid,g*scale(c+tau if quadratic else c));gap=max(gap,(w-g)*scale(c-tau))
        z0=min(.1*top,chi)
        limit=2.*z0-z0*z0/chi
        qmin=root/top
        # If the total mass were different, alpha would grow as its
        # cube root. Quote the lowest hypothetical mass that could reach
        # this gain even at q=.1 under this bound.
        row.update({label+'_projection':top,label+'_grid':grid,label+'_gap':gap,
               label+'_gain':limit,label+'_qmin':qmin,label+'_cannot':int(limit<gain-1.e-6),
               label+'_need_MJ':mass*(qmin/.1)**3})
        assert top+1.e-6>=grid
        if label=='point':
            assert qmin+1.e-6>=float(r['q_lower_gain'])
            assert limit+1.e-6>=float(r['sim_best'])
    # An independent set of continuous orbits off the evaluation grid.
    Z=qmc.Sobol(6,scramble=True,seed=int(f*1.e7)+23).random_base2(10)
    f1=f+(Z[:,0]*2.-1.)*half
    X=a.shape(Z[:,1:],1./f1)[:,h]*scale(f1)[:,None]
    cross=X@R;trial=.2*cross-.01*np.sum((X@H.T)**2,axis=1)
    assert np.max(cross)<row['interval_projection']+1.e-6
    assert np.max(trial)<row['interval_gain']+1.e-6
    row.update(sample_peak=trial.max(),sample_norm=cross.max(),validate=len(trial))
    return row
def run(key,level):
    rows=ll.read(geo.R/('limits_'+key+'.csv'))
    ans=[]
    for setting in sorted({r['setting'] for r in rows}):
        if 'raw' in setting:continue
        a=geo.Dual(key,setting)
        for r in rows:
            if r['body']!='B' or r['setting']!=setting:continue
            if r['source'] not in ('max','catalog','catalog_angle'):continue
            if level>0 and r['source']!='max' and setting=='solo':continue
            q=bound(a,r,*( (12,40,128) if level==1 else (4,10,48) if level==0 else (16,24,96,True) if level==2 else (40,40,160,True)))
            ans.append(q)
            print(key,setting,r['source'],*(round(float(q[k]),4) for k in ('period','delta','point_gain','interval_gain','point_qmin','interval_qmin')),flush=True)
    geo.R.mkdir(exist_ok=True)
    ll.write(geo.R/('bound'+str(level)+'_'+key+'.csv'),ans)
if __name__=='__main__':
    group,target,precision=sys.argv[1:]
    if target=='all':target=geo.KEYS[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    run(target,int(precision))
