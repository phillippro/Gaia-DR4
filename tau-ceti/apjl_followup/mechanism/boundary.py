"""Stress tests on measured windows. No fitted astrometric residual enters the images."""
from refit import *
from mask_test import solve
from scipy.stats import spearmanr
def prod(u):
    # Legendre basis P_0 through P_4 and derivatives wrt a coordinate in pixels.
    y=u*u
    return (np.stack([1+y*0,u,1.5*y-.5,2.5*u*y-1.5*u,(35*y*y-30*y+3)/8],1),
        np.stack([u*0,2+u*0,6*u,15*y-3,35*y*u-15*u],1))
def terms(rx,rz,cov):
    x,dx=prod(rx*2.)
    z,dz=prod(rz*2.)
    ki=np.array([0]*15+[1]*3+[2]*3+[3]*3+[4]*3)
    ix=np.array([0]*5+[1]*4+[2]*3+[3]*2+[4]+[0,0,1]*4)
    iz=np.array(list(range(5))+list(range(4))+list(range(3))+[0,1,0]+[0,1,0]*4)
    C=cov[:,ki]
    return np.array([x[:,ix]*z[:,iz]*C,dx[:,ix]*z[:,iz]*C,x[:,ix]*dz[:,iz]*C])

def quick_fit(x,wt,p):
    # Linear least squares simultaneous with fixed flux and sky columns.
    A=np.concatenate((p.transpose(1,2,0),np.ones((*x.shape,1))),axis=2)
    n=(wt>0).sum(1)
    sc=np.maximum(np.sqrt((wt[:,:,None]*A*A).sum(1)),1.e-10)
    Z=A/sc[:,None,:]
    H=np.swapaxes(Z*wt[:,:,None],1,2)
    gram=H@Z
    valid=(n>=24)&(np.linalg.det(gram)>1.e-7)
    beta=np.full((len(x),4),np.nan)
    beta[valid]=np.linalg.solve(gram[valid],(H[valid]@x[valid,:,None]))[:,:,0]/sc[valid]
    beta[beta[:,0]<=0]=np.nan
    return beta[:,1:3]/beta[:,:1]

def refit_unit(q,I,table):
    ctrl=(q.role=='control').values
    training=q[ctrl]
    J=I[ctrl,1:-1]-bg_charge(training.bg.values)[:,None,None]
    N=J.reshape(sum(ctrl),-1)
    N/=N.sum(1)[:,None]
    X=design(training,4)[0]
    reg=np.eye(X.shape[1]);reg[0,0]=0.
    co=np.linalg.solve(X.T@X+reg,X.T@N)
    a=q[~ctrl].copy()
    w=I[~ctrl]
    center=w[:,1:-1]
    A=center.reshape(len(a),-1)
    u=np.column_stack([np.ones(len(a)),np.clip((a.nu.values-1.5)/.2,-2,2),a.rate.values,(a.mu.values-995.)/980.,a.year.values/2.75])
    x=a.rx.values;z=a.rz.values
    P=terms(x,z,u)
    np.testing.assert_allclose(P,design(a,4),atol=1.e-9)
    unit=int(a.cell.iloc[0])%100
    # Use the threshold learned exclusively on the opposite partition.
    limit=np.where(a.fold.values<2,table.loc[unit,'B'],table.loc[unit,'A'])
    limit=np.where(a.role.values=='case',table.loc[unit,'all'],limit)
    same=table.loc[unit,'all']
    mask=center<limit[:,None,None]
    al=mask&(w[:,:-2]<limit[:,None,None])&(w[:,2:]<limit[:,None,None])
    ac=mask.copy()
    ac[:,:,1:] &=mask[:,:,:-1]
    ac[:,:,:-1]&=mask[:,:,1:]
    g0=(center<same)
    g1=g0&(w[:,:-2]<same)&(w[:,2:]<same)
    x0=1./np.maximum(A+100.,100.)
    p=P@co
    b1,b2=[quick_fit(A,x0*keep.reshape(len(a),-1),p) for keep in (g0,g1)]
    a['baseline']=(b1[:,0]-b2[:,0])*58920.
    a['prevok']=np.maximum(abs(b1),abs(b2)).max(1)<.2
    # Jointly compute five paths, with an independent shift of the initial
    # condition for each of the two AL masks.
    n=len(a)
    ii=np.tile(np.arange(n),5)
    U=A[ii];cov=u[ii]
    wt=x0[ii]*np.concatenate([mask,al,ac,mask,al]).reshape(len(ii),-1)
    D=np.zeros((len(ii),2));D[n*3:,0]=.01
    p0=np.zeros(len(ii))
    jump=np.zeros(len(ii))
    ok=np.ones(len(ii),bool)
    for j in range(7):
        d=terms(x[ii]+D[:,0],z[ii]+D[:,1],cov)@co
        step=quick_fit(U,wt,d)
        size=abs(step).max(1)
        ok&=np.isfinite(size)&(size<.3)
        D[ok]+=step[ok]
        ok&=np.max(abs(D),axis=1)<.20
        jump=np.maximum(jump,size)
        if j==0:
            once=D[:,0].reshape(5,n)
            a['once']=(once[0]-once[1])*58920.
            a['onceok']=ok[:n]&ok[n:2*n]
        D[~ok]=0.
    valid=(ok&(size<1.e-4)).reshape(5,n)
    xfit=D[:,0].reshape(5,n)
    a['al_shift']=(xfit[0]-xfit[1])*58920.
    a['ac_shift']=(xfit[0]-xfit[2])*58920.
    a['restart']=(xfit[3]-xfit[4])*58920.
    a['stable']=valid.all(0)
    a['only_al']=valid[0]&valid[1]
    a['edge']=~(mask[:,:,0].all(1)&mask[:,:,-1].all(1))
    a['extra_al']=mask.sum((1,2))-al.sum((1,2))
    a['extra_ac']=mask.sum((1,2))-ac.sum((1,2))
    a['difference']=a.restart-a.al_shift
    # Avoid silently consuming a zero for a failed trajectory.
    a.loc[~a.stable,['ac_shift','restart','difference']]=np.nan
    a.loc[~a.only_al,'al_shift']=np.nan
    a.loc[~a.prevok,'baseline']=np.nan
    a.loc[~a.onceok,'once']=np.nan
    return a

def compute():
    m=unpack('refit_index')
    with np.load(TMP/'refit_win.npz') as h:Y=h['Y']
    t=load('threshold_levels')
    t=t[t.unit!='all'].copy();t.unit=t.unit.astype(int)
    table=t.pivot(index='unit',columns='part',values='limit')
    parts=[]
    for j,(k,q) in enumerate(m.groupby('cell')):
        g=refit_unit(q,Y[q.index].astype(float),table)
        parts.append(g)
        if j%20==19:print('Completed boundary',j+1,flush=True)
    r=pd.concat(parts,ignore_index=True)
    pack('boundary',r)
    return r

def star_medians(a,col):
    s=a.groupby(['sid','fov'])[col].agg(['median','size']).reset_index()
    keep=s[s['size']>=5].pivot(index='sid',columns='fov',values='median').dropna()
    # At most eight CCDs enter a visit. Require three visits independently.
    v=a.groupby(['sid','fov']).idx.nunique().unstack().reindex(keep.index)
    m=keep.loc[v.min(axis=1)>=3].copy()
    m.columns=['first','second']
    m['delta']=m.second-m['first']
    m['common']=.5*(m['first']+m.second)
    return m.join(a.drop_duplicates('sid').set_index('sid')[['g_ipd','G','nu','source_id']]).rename(columns={'g_ipd':'g_model'}).reset_index()

def stats(a):
    a=a[(a.role=='field')|(a.sid==0)].copy()
    keep=a.stable
    q=a[keep]
    save('boundary_checks',[dict(role=key,all=len(g),usable=g.stable.sum(),conv_al=g.only_al.sum(),n=g.sid.nunique(),
        edge=g.edge.sum(),al=g[g.stable].extra_al.median(),ac=g[g.stable].extra_ac.median(),
        median=abs(g.difference).median(),q95=abs(g.difference).quantile(.95),over10=(abs(g.difference)>10).sum())
        for key,g in a.groupby('role')])
    names=['first','second','common','delta']
    rows=[];stars=[];tests=[];fields=[]
    for mode,y,feature in [('original',a[a.prevok],'baseline'),('other_threshold',a[a.onceok],'once'),
                    ('nonlinear',q,'al_shift'),('AC',q,'ac_shift'),('all_converged_AL',a[a.only_al],'al_shift'),
                    ('no_edge_AL',q[~q.edge],'al_shift'),('no_edge_AC',q[~q.edge],'ac_shift')]:
        assert y[feature].notna().all()
        r=star_medians(y,feature)
        stars.append(r.assign(analysis=mode))
        z=r[r.sid>0]
        if mode=='original':
            u=load('refit_stars').query('role=="field" and variant=="base" and limit==.2').sort_values('sid')
            np.testing.assert_array_equal(z.sid,u.sid)
            np.testing.assert_allclose(z[names],u[names],atol=.002)
        for label,w in [('all',z),('grid',z[z.g_model.between(2.5,4.9)])]:
            if label=='grid' and mode not in ['nonlinear','original','AC']:continue
            for entry in fit(w,names,B=500 if mode in ('nonlinear','AC') else 180):
                if entry['quantity'] in names:rows.append(dict(analysis=mode,scope=label,**entry))
        if mode not in ['original','other_threshold','nonlinear','AC']:continue
        subset=y[y.sid>0].copy()
        subset['al']=subset[feature]
        h,n,nstars=solve(subset,'main')
        z=load('replication_cells').query('variant=="main"').set_index('cell').sort_index()
        z=z.join(h[['observed']].rename(columns={'observed':'proxy'}))
        assert not z.proxy.isna().any()
        z['proxy']-=z.groupby(['row','fov']).proxy.transform('mean')
        fields.append(z.reset_index()[['cell','fov','row','af','proxy','value','observed']].assign(analysis=mode))
        proj=np.c_[pd.get_dummies(z.row+10*z.fov),pd.get_dummies(z.af+10*z.fov)].astype(float)
        def remove(x):return x-proj@np.linalg.lstsq(proj,x,rcond=None)[0]
        for target in ('observed','value'):
            m=z[target].values
            for which in ['same','other']:
                f=z.proxy.values if which=='same' else z.loc[z.index%100+100*(3-z.fov),'proxy'].values
                test=dict(analysis=mode,target=target,field=which,windows=n,stars=nstars,rho=spearmanr(m,f)[0],
                    residual=spearmanr(remove(m),remove(f))[0],rms_model=np.mean(f*f)**.5,rms=np.mean(m*m)**.5,
                    rms_left=np.mean((m-f)**2)**.5)
                tests.append(test)
    out=save('boundary_results',rows)
    save('boundary_stars',pd.concat(stars,ignore_index=True))
    save('boundary_maps',pd.concat(fields,ignore_index=True))
    r=save('boundary_transfer',tests)
    print(out.pivot(index=['analysis','scope'],columns='quantity',values='coefficient').round(1))
    print(r.query('target=="value"').round(3).to_string(index=False))

def matched():
    # Compare matched-G controls and true stars for the *linear* mask test.
    a=load('refit_stars').query('variant=="base" and limit==.2')
    z=a.query('role=="control"')
    z=z[z.groupby('sid').trial.transform('size')==7].copy()
    ref=z.drop_duplicates('sid').sort_values('sid')
    t=a.query('role=="field"').copy()
    t=t[t.g_model.between(2.5,4.9)&t.nu.between(ref.nu.min(),ref.nu.max())].copy()
    keys=['first','second','common','delta']
    X=design_mag(t.g_model,t.nu)
    out=[];curve=t[['sid','G','g_model','nu','source_id']].copy()
    for key in keys:
        q=z.pivot(index='sid',columns='trial',values=key)
        np.testing.assert_array_equal(q.index,ref.sid)
        pred=[]
        for target in t.itertuples():
            idx=np.argsort(abs(ref.nu.values-target.nu),kind='stable')[:10]
            pred.append(np.median([np.interp(target.g_model,GRID,q.values[j]) for j in idx]))
        curve[key]=t[key].values
        curve[key+'_control']=pred
        for kind,y in [('real',t[key].values),('matched_control',np.array(pred)),('difference',t[key].values-pred)]:
            out.append(dict(quantity=key,source=kind,n=len(t),controls=len(ref),lo=ref.nu.min(),hi=ref.nu.max(),
                coefficient=huber(X,y)[-1]))
    save('matched_profiles',curve)
    print(save('matched_coefficients',out).pivot(index='source',columns='quantity',values='coefficient').round(1))
from external import matrix as design_mag
def run():
    matched()
    s=unpack('boundary') if '--reuse' in sys.argv else compute()
    stats(s)
if __name__=='__main__':run()
