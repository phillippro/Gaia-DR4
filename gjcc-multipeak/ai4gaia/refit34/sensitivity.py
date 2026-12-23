"""Checks on the angular prior, time support, RV amplitude and catalogue alternatives."""
from joint import *
def run(sid):
    rv=pd.read_csv('rv_epochs.csv',dtype={'source_id':str})
    rv=rv[rv.source_id==sid]
    nss=pd.read_csv('catalogues/nss.csv',dtype={'source_id':str})
    oo=pd.read_csv('catalogues/openorbit.csv',dtype={'source_id':str})
    cats=nss[(nss.source_id==sid)&(nss.table=='nss_two_body_orbit')].period
    draw=np.vstack([np.load('cache/'+sid+'_'+str(i)+'.npz')['draw'] for i in [0,1]])
    P=draw[:,0];a=draw[:,5];plx=draw[:,13]
    lr,dark,_,_,_=rvfit(rv,draw)
    w=wnorm(lr); wd=wnorm(dark)
    # The apparent photocentre mass function, for positive fitted geometric parallaxes only.
    # It equals the single-lined dynamical mass function without sin(i)^3 only for a dark secondary.
    valid=plx>0
    f=(a/np.maximum(plx,.01))**3/(P/365.25)**2
    ix=list(DATA).index(sid)+1
    out=dict(idx=ix,source_id=sid)
    for name,wt in [('free',w),('dark',wd),('small',w*(draw[:,3]<3))]:
        out['P50_'+name]=q(P,wt)[1]
        out['p_gt3344_'+name]=wt@(P>OLD)/wt.sum()
        out['p_gtspan_'+name]=wt@(P>np.ptp(read(sid)[0])*365.25)/wt.sum()
        out['p_plxpos_'+name]=wt@valid/wt.sum()
        for k,x in zip([16,50,84],q(f,wt*valid)):out['fph_'+name+str(k)]=x
    for name,period in [('NSS',cats.iloc[0] if len(cats) else np.nan),('OO',oo[oo.source_id==sid].period_days.iloc[0])]:
        out[name+'_d']=period
        for tag,wt in [('ast',np.ones(len(w))/len(w)),('joint',w)]:
            out[name+'10_'+tag]=np.sum(wt[abs(P/period-1)<.1]) if np.isfinite(period) else np.nan
    # maximum perspective term using the inferred linear proper motion, parallax and mean RV
    m=DATA[sid]['metadata']
    t,p,pf,*_=read(sid)
    vel=m['radial_velocity']
    out['persp_uas95']=np.nan
    if vel is not None:
        v=np.abs(t*vel*plx[:,None]/(4.74047*206264806.25)*(t*(np.sin(p)*draw[:,11,None]+np.cos(p)*draw[:,12,None])+pf*plx[:,None]))
        out['persp_uas95']=q(1000*v.max(axis=1),w,[.95])[0]
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:df=pd.DataFrame(pool.map(run,DATA))
    df.to_csv('sensitivity.csv',index=False,float_format='%.9g')
    print(df.loc[df.idx.isin([2,9,10,12,17,33]),['idx','NSS10_ast','NSS10_joint','OO10_ast','OO10_joint','fph_dark16','fph_dark50','fph_dark84','p_gtspan_small']].round(5).to_string(index=False))
    print('largest perspective 95%',df.persp_uas95.max())
