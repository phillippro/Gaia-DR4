"""External ephemerides as controls, with a signed angular response."""
from study import *
from itertools import product

# Sutlieff et al. 2026, Table 4, modes. P and T in Julian years.
PIC=dict(b=dict(P=23.77,T=1990.27,e=.105,w=23.7,i=88.993,node=211.787,a=10.07,m=8.7),
         c=dict(P=3.29,T=2019.490,e=.307,w=-114.9,i=88.93,node=211.08,a=2.70,m=8.7))
MJ=0.000954588
MS=1.789

def orbit_sky(t,p):
    M=2*np.pi*((np.asarray(t)-p['T'])/p['P']+.5)
    M=M%(2*np.pi)-np.pi
    e=p['e']
    E=M.copy()
    for j in range(13):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    close(E-e*np.sin(E),M,1.e-11)
    x,y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
    w,i,n=np.deg2rad([p['w'],p['i'],p['node']])
    u=x*np.cos(w)-y*np.sin(w)
    v=(x*np.sin(w)+y*np.cos(w))*np.cos(i)
    return np.column_stack([u*np.sin(n)+v*np.cos(n),u*np.cos(n)-v*np.sin(n)])

def reflex(s,p):
    return -np.sum(orbit_sky(s.a.year_offset.values+2017.5,p)*s.X[:,:2],axis=1)

def angular(p,plx,inner=0.):
    # c is interior to b. Its Jacobi displacement of the star uses Mstar+Mc.
    return 1.e3*plx*p['a']*p['m']*MJ/(MS+MJ*(p['m']+inner))

def sign_check(s):
    # Nowak et al. 2020, table 2.
    a=np.array([[58889.140,-67.35,-112.60],[58891.065,-67.70,-113.18],[58916.043,-71.89,-119.60]])
    t=(a[:,0]-51544.5)/Y+2000.
    p=PIC['c']
    pred=orbit_sky(t,p)*s.st.parallax*p['a']
    dist=np.linalg.norm(pred-a[:,1:],axis=1)
    assert (np.sign(pred)==np.sign(a[:,1:])).all() and dist.max()<10.
    store_table('pic_sign',pd.DataFrame(dict(mjd=a[:,0],east_mas=a[:,1],north_mas=a[:,2],
        model_east_mas=pred[:,0],model_north_mas=pred[:,1],distance_mas=dist)))
    print('GRAVITY position check, mas:',pred.round(2),'distance',dist.round(2))
    return dist

def held(s,m,y,X):
    """Forecast each time group, including the change in the initial AF reduction."""
    out=np.zeros(len(y))
    for k,gg in enumerate(np.unique(s.g)):
        use=s.g!=gg
        z=y+s.fold[k,:,m]-s.y[:,m]
        b,_,r,_=np.linalg.lstsq(X[use],z[use],rcond=None)
        assert r==X.shape[1]
        out[~use]=z[~use]-X[~use]@b
    return out

def jack(s,m,y,X):
    betas=[]
    for k,gg in enumerate(np.unique(s.g)):
        use=s.g!=gg
        z=y+s.fold[k,:,m]-s.y[:,m]
        b=np.linalg.lstsq(X[use],z[use],rcond=None)[0]
        betas.append(b[-1])
    return np.array(betas)

def pic_test():
    s=beta_star()
    check=sign_check(s)
    b,c=PIC['b'],PIC['c']
    alpha_b=angular(b,s.st.parallax,c['m'])
    alpha_c=angular(c,s.st.parallax)
    B,C=reflex(s,b),reflex(s,c)
    X=s.X
    T=s.a.year_offset.values
    accel=.5*T[:,None]**2*X[:,:2]
    C4=kepler(s.a,Y*c['P'],c['e'],2451545.+Y*(c['T']-2000))
    close(residual(C4,C),0.,1.e-8)
    signs=np.random.default_rng(23122521).choice([-1.,1.],(BOOT,s.st.groups))[:,s.g-1]
    v=s.a.copy()
    v['b_uas']=alpha_b*B
    v['c_uas']=alpha_c*C
    rows=[]
    grid=[]
    for m,method in enumerate(METHODS):
        row_model(s,m)
        for name in NAMES:
            param=coefs(m,name)
            bias_all=s.corr(param)
            y=s.y[:,m]-bias_all[0]
            tag=method+'_'+name
            v[tag+'_bias_uas']=bias_all[0]
            for how,D,off in [('predicted_b',X,alpha_b*B),('free_b',np.c_[X,B],0.),
                               ('curvature',np.c_[X,accel],0.),('no_b',X,0.)]:
                r=y-off
                H=np.c_[D,C]
                q=project(H)
                inv=np.linalg.pinv(H)
                b0=inv@r
                R=r-H@b0
                Hdiag=(q*q).sum(1)
                wild=signs@(R/np.sqrt(1-Hdiag)*inv[-1])
                calshift=(bias_all[0]-bias_all[1:])@inv[-1]
                total=b0[-1]+wild+calshift
                lo,hi=interval(total)
                d_lo,d_hi=interval(b0[-1]+calshift)
                no=held(s,m,r,D)
                fit=held(s,m,r,H)
                fixed=held(s,m,r-alpha_c*C,D)
                leave=jack(s,m,r,H)
                r0=residual(D,r)
                sig=residual(D,C)*alpha_c
                co=np.linalg.lstsq(np.c_[D,C4],r,rcond=None)[0][-4:]
                radius=np.linalg.svd(co.reshape(2,2),compute_uv=False)[0]
                d=dict(method=method,model=name,outer=how,n=len(y),ng=s.st.groups,alpha_b=alpha_b,
                 expected=alpha_c,alpha_fit=b0[-1],lo=lo,hi=hi,cal_lo=d_lo,cal_hi=d_hi,
                 omitting_min=leave.min(),omitting_max=leave.max(),rms_0=rms(no),rms_fit=rms(fit),
                 rms_fixed=rms(fixed),gain_fit=rms(no)-rms(fit),gain_fixed=rms(no)-rms(fixed),
                 corr=np.dot(sig,r0)/(np.linalg.norm(sig)*np.linalg.norm(r0)),template_rms=rms(sig),
                 free_orientation_radius=radius,b_fit=(b0[-2] if how=='free_b' else np.nan),
                 peak_leverage=Hdiag.max(),condition=np.linalg.cond(H))
                rows.append(d)
                if how=='predicted_b':
                    v[tag+'_no_c']=r0
                    v[tag+'_fitted_c']=sig*b0[-1]/alpha_c
                    v[tag+'_predicted_c']=sig
                    v[tag+'_held_no']=no
                    v[tag+'_held_fit']=fit
                    v[tag+'_held_fixed']=fixed
            # One-at-a-time checks are not independent samples from the orbit posterior.
            for k,deltas in dict(P=[-.03,.07],T=[-.027,.018],e=[-.025,.019],
                                  w=[-2.4,2.6],node=[-.04,.05],i=[-.09,.11],b_mass=[-2.5,2.6]).items():
                for delta in deltas:
                    c_new=c.copy()
                    b_new=b.copy()
                    if k=='b_mass':b_new['m']+=delta
                    else:c_new[k]+=delta
                    r=y-angular(b_new,s.st.parallax,c['m'])*B
                    cvec=reflex(s,c_new)
                    fit=np.linalg.lstsq(np.c_[X,cvec],r,rcond=None)[0][-1]
                    grid.append(dict(method=method,model=name,key=k,delta=delta,radius=fit,
                      gain=rms(held(s,m,r,X))-rms(held(s,m,r,np.c_[X,cvec]))))
    f=pd.DataFrame(rows)
    store_table('pic_test',f)
    store_table('pic_visits',v)
    store_table('pic_sensitivity',grid)
    dump('pic_inputs',dict(star=vars(s.st),orbits=PIC,alpha_b=alpha_b,alpha_c=alpha_c,
              max_distance_mas=check.max(),b_outside=not 2.81<=s.st.G<=3.81))
    print(f[(f.method=='median')&(f.outer=='predicted_b')][['model','expected','alpha_fit','lo','hi','rms_0','rms_fit','rms_fixed']].round(2).to_string(index=False))

if __name__=='__main__':
    if '--direction' in sys.argv:sign_check(beta_star())
    else:pic_test()
