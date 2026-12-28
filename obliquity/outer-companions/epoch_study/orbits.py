"""Eccentric orbit profile over the blind flags. No priors from RVs or catalog solutions."""
from census import *
from scipy.optimize import minimize
from scipy.optimize import brentq
def solve(o,P,e,phase):
    M=o['t']*2*pi/np.array(P)[:,None]+np.array(phase)[:,None]
    e=np.array(e)[:,None]
    H=M.copy()
    for _ in range(11):H-=(H-e*np.sin(H)-M)/(1-e*np.cos(H))
    coords=(np.cos(H)-e,np.sqrt(1-e*e)*np.sin(H))
    sky=np.stack([o['E'],o['N']],axis=1)/o['s'][:,None]
    V=np.concatenate([sky*xy[:,:,None] for xy in coords],axis=2)
    q=o['q'];z=o['z']
    A=V-q@(q.T@V);AT=A.transpose(0,2,1)
    # Four linear Thiele-Innes coefficients in east/north order.
    b=np.linalg.solve(AT@A,(AT@z)[:,:,None])[:,:,0]
    res=z-np.einsum('ijk,ik->ij',A,b)
    return np.einsum('ij,ij->i',res,res),b
def physical(b,P,s):
    vals=np.linalg.svd(b.reshape(-1,2,2),compute_uv=False)
    alpha=vals[:,0];inc=np.rad2deg(np.arccos(np.clip(vals[:,1]/alpha,0,1)))
    # Dark companion, exact two-body mass relation in AU, solar mass, years.
    z=alpha*s['dist_pc']/1000/P**(2./3.)
    ms=s['star_msun'];m=np.zeros_like(z)
    for _ in range(24):m+=(z*(ms+m)**(2/3)-m)*(ms+m)/(ms+m/3)
    assert np.allclose(m/(ms+m)**(2/3),z,rtol=1.e-9,atol=1.e-13)
    return alpha,inc,m/JUP
def fit(st,x,d):
    o=system(st,x)
    pmin=max(.6,5*st['period_d']/365.25)
    uni=np.unique(np.r_[np.geomspace(pmin,25,105),1/np.linspace(1/8,1/pmin,50) if pmin<8 else [],float(d['period_yr'])])
    ep=[[0.,0.]]+[[e,f] for e in (.25,.5,.7,.85) for f in np.arange(20)*np.pi/10]
    P=np.repeat(uni,len(ep));e,phase=np.tile(np.array(ep),(len(uni),1)).T
    vals=[];Bs=[]
    for i in range(0,len(P),512):
        sl=slice(i,i+512);a,b=solve(o,P[sl],e[sl],phase[sl])
        vals.append(a);Bs.append(b)
    L=np.concatenate(vals);B=np.vstack(Bs)
    def fn(u):return solve(o,[np.exp(u[0])],[u[1]],[u[2]])[0][0]
    picks=[];opt=[]
    for i in np.argsort(L):
        if all(abs(np.log(P[i]/P[k]))>.12 or abs(e[k]-e[i])>.3 for k in picks):
            picks.append(i)
            f=minimize(fn,(np.log(P[i]),e[i],phase[i]),method='L-BFGS-B',bounds=[(np.log(pmin),np.log(25)),(0,.85),(None,None)])
            if np.isfinite(f.fun):opt.append(f.x)
        if len(picks)>=5:break
    new=np.array(opt);p=np.exp(new[:,0])
    l,b=solve(o,p,new[:,1],new[:,2])
    P=np.r_[P,p];L=np.r_[L,l];B=np.vstack([B,b]);e=np.r_[e,new[:,1]];phase=np.r_[phase,new[:,2]]
    i=np.argmin(L);sst=o['z']@o['z']
    assert L[i]<=sst*(1.-float(d['score']))+1.e-5
    da,inc,m=physical(B,P,st)
    # A descriptive envelope only. It allows RSS 10% above the best over the grid.
    ok=(L<=1.10*L[i])
    a=st['star_msun']; Pin=st['period_d']/365.25
    # Characteristic quadrupole frequency for the fitted orbit, without orientation factor.
    nu=.75*2*pi/Pin*(m*JUP/(a+m*JUP))*(Pin/P)**2*(1-e*e)**(-1.5)
    hi=float(P[ok].max());lo=float(P[ok].min())
    flag='shape unresolved'
    if int(d['annual_warning']) or .85<=P[i]<=1.15:flag='annual ambiguity'
    elif int(d['blended_warning']):flag='image contamination'
    elif int(d['periodic_over_acc']) and hi<24.99 and hi/lo<2. and m[i]<13:flag='check planetary interpretation'
    elif np.min(m[ok])>13:flag='high mass scale'
    elif int(d['periodic_over_acc']):flag='curved, mass or period uncertain'
    def rng(name,v):return {name:float(v[i]),name+'_min':float(v[ok].min()),name+'_max':float(v[ok].max())}
    return dict(host=st['host'],source_id=st['source_id'],review=flag,lambda_deg=st['lambda_deg'] if st['host']!='TOI-4504' else '',
        lambda_err_deg=st['err_deg'] if st['host']!='TOI-4504' else '',angle_ok=st['angle_ok'],p_screen=d['p_joint'],p_after_acc=d['p_curved'],
        **rng('P_yr',P),**rng('ecc',e),**rng('dark_Mj',m),**rng('folded_i_deg',inc),**rng('quad_rad_yr',nu),
        alpha_mas=da[i],phase_rad=phase[i]%(2*pi),rss_fraction=L[i]/sst,upper_edge=int(hi>24.99),flagged_fraction=d['flagged_fraction'])
if __name__=='__main__':
    stars={s['host']:s for s in samples()};data=epochs()
    rows=[]
    for r in csvread(R/'motion_flags.csv'):
        s=stars[r['host']];z=fit(s,data[s['source_id']],r);rows.append(z)
        print(s['host'],*(round(z[k],3) for k in ['P_yr','ecc','dark_Mj','P_yr_min','P_yr_max']),z['review'],flush=True)
    write(R/'kepler_profiles.csv',rows)
