"""Relative-velocity predictions and blind-to-noise injection checks with observed APOGEE line residuals."""
from spectra import *
import ctypes as ct
from datetime import date,timedelta
fn=ct.CDLL(str((ded/'work/six/tree.so').resolve())).solve
arr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
fn.argtypes=[ct.c_int,arr,arr,arr,ct.c_int,arr,ct.c_double,ct.c_double]
gridmass=np.load(ded/'work/six/data.npz')['grid']
obs=pd.read_csv(ded/'work/six/apogee.csv').sort_values('t')
table=pd.read_csv(ded/'results/chosen.csv')
def predict(t,k,fold=-1,step=.025):
    s=table[(table['mode']=='field')&(table.k==k)&(table.fold==fold)].iloc[0]
    a=np.load(ded/'results/fits'/s.filename)
    x=a['x'];N=4 if k==22 else 3
    m=x[:N].copy();m[3:]=np.exp(m[3:])
    mags=np.array([np.interp(m,gridmass[:,0],c) for c in gridmass[:,2:].T])
    mags[:,1:3]+=x[N:N+2]
    f=10**(-.4*mags)*np.minimum(1,m/.079)**6
    f=f/f.sum(1,keepdims=True)
    assert np.allclose(f[1],a['fg'])
    vel=np.zeros((len(t),N,3))
    assert np.all(np.diff(t)>0)
    assert not fn(k,m,x[N+5:].copy(),np.ascontiguousarray(t,float),len(t),vel,step,0.)
    return vel[:,:,2]-vel[:,0:1,2],f[4]
def future():
    rows=[]
    dates=[date(2027,2,1)+timedelta(days=i) for i in range(210)]
    ts=np.array([(d-date(2000,1,1)).days-17.5*365.25 for d in dates])
    vs=np.array([[predict(ts,k,j)[0] for j in range(-1,5)] for k in [3]],float)[0]
    a=np.array([predict(ts,22,j)[0] for j in range(-1,5)])
    b=np.array([predict(ts,22,j,.0125)[0] for j in range(-1,5)])
    print('step-halving max change C vs A',abs(a[:,:,2]-b[:,:,2]).max())
    for i,d in enumerate(dates):
        T=vs[:,i,2];U=a[:,i,2]
        sep=np.minimum(abs(U),abs(U-a[:,i,1]))
        rows.append(dict(date_UTC_noon=str(d),triple_C_A_med=np.median(T),double_binary_C_A_med=np.median(U),double_binary_min=U.min(),double_binary_max=U.max(),delta_medians=np.median(U)-np.median(T),min_gap=max(0,T.min()-U.max(),U.min()-T.max()),worst_separation_from_A_B=sep.min(),median_nearest_sep=np.median(sep)))
    z=pd.DataFrame(rows);z.to_csv('results/stkm_forecast.csv',index=False)
    print(z.nlargest(2,'worst_separation_from_A_B').to_string(index=False));print('maximum nonoverlap',max(z.min_gap))
def test():
    v,Y,masks=spectra('2M16375183+2831560')
    t=obs.t.to_numpy()
    assert np.allclose(v.jd,obs.jd,rtol=0,atol=.002)
    sol={k:predict(t,k) for k in [3,22]}
    rows=[]
    for k,(dv0,f) in sol.items():
        print(k,f,dv0)
        for j,md in enumerate(v.mjd):
            rows.append(dict(model=k,mjd=md,B_A=dv0[j,1],C_A=dv0[j,2],H_frac_C=f[2]))
    pd.DataFrame(rows).to_csv('results/stkm_velocities.csv',index=False)
    # Work in primary rest frame with same usable pixels in each visit
    U=[];K=[]
    for a,y,m in zip(v.itertuples(),Y,masks):
        x=grid+a.vhelio
        U.append(np.interp(x,grid,y));K.append(np.interp(x,grid,m.astype(float))>.999)
    keep=np.all(K,axis=0);x=grid[keep]
    blocks=np.where(keep)[0]//100
    Y=np.array(U)[:,keep]
    rng=np.random.default_rng(631)
    signs=rng.choice([-1.,1.],size=(4000,86))
    tests=[]
    for primary,cool in [(0,6),(0,7),(1,7),(2,7),(0,4)]:
        A=template(primary);C=template(cool)
        B=np.c_[np.ones(len(x)),A(x),A(x,1),A(x,2)]
        q=np.linalg.qr(B)[0]
        def project(z):
            dz=z-z.mean(0)
            return dz-(dz@q)@q.T
        def model(k,move=True):
            velocities,frac=sol[k]
            z=np.zeros_like(Y)
            for i in range(1,3):
                ds=velocities[:,i] if move or i==1 else np.zeros(len(Y))
                z+=frac[i]*C(x[None,:]-ds[:,None])
            return project(z)
        reference=model(3)
        # Distinguish C velocity changes from inconsistent adopted light ratios.
        b3=project(C(x[None,:]-sol[3][0][:,1,None]))
        c3=project(C(x[None,:]-sol[3][0][:,2,None]))
        c22=project(C(x[None,:]-sol[22][0][:,2,None]))
        design=np.stack([b3.ravel(),c3.ravel()],axis=1)
        proj=np.linalg.qr(design)[0]
        def rem(W):
            return (W.ravel()-proj@(proj.T@W.ravel())).reshape(W.shape)
        deltaC=rem((c22-c3)*sol[22][1][2])
        for name,signal,noise in [('C_velocity_only',deltaC,rem(project(Y))),('triple_vs_22',model(22)-reference,project(Y)-reference),('C_motion_vs_static',model(22)-model(22,False),project(Y)-model(22,False))]:
            ss=np.sum(signal**2)
            fitted=np.sum(signal*noise)/ss
            res=noise-signal*fitted
            terms=np.bincount(blocks,weights=np.sum(signal*res,axis=0),minlength=86)/ss
            sim=signs@terms
            tests.append(dict(primary=primary,cool=cool,test=name,npixels=len(x),blocks=len(set(blocks)),rms_template=np.sqrt(np.mean(signal**2)),observed_scale=fitted,bootstrap_sd=sim.std(),null_95=np.quantile(sim,.95),nominal_snr=1/sim.std(),recovery=np.mean(1+sim>np.quantile(sim,.95))))
    z=pd.DataFrame(tests);z.to_csv('results/stkm_injection.csv',index=False)
    print(z.round(3).to_string(index=False))
if __name__=='__main__':test();future()
