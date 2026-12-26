"""Paired blind period recovery on independent visits, with direct refit checks."""
from study import *
from recover import directions
COUNT=512
RADII=[300.,600.]
def measure(stars,names):
    rng=np.random.default_rng(INJECT_SEED)
    B=np.array([[coefs(m,k)[0] for k in names] for m in range(2)])
    log=[]
    for k,s in enumerate(stars):
        X=s.X
        Q=project(X)
        M=np.eye(len(X))-Q@Q.T
        trial=wave(s.a,GRID)
        qt=project(M@trial).transpose(0,2,1)
        for period,A in zip(P,wave(s.a,P)):
            beta=directions(rng,COUNT)
            unit=(beta@(qt@A).reshape(-1,4).T).reshape(COUNT,len(GRID),4)
            close(unit[:3],(qt@(A@beta[:3].T)).transpose(2,0,1),1.e-8)
            unit2=np.einsum('ijk,ijk->ij',unit,unit)
            T=np.c_[X,A]
            inv=np.linalg.pinv(T)[-4:]
            transfer=(inv@(A@beta.T)).T
            close(transfer,beta,1.e-8)
            for m,method in enumerate(METHODS):
                y=s.y[:,m]-s.corr(B[m])
                base=qt@y.T
                power=np.sum(base**2,axis=1)
                cross=np.einsum('ijk,jkl->lij',unit,base)
                for amp in RADII:
                    idx=np.argmax(amp*amp*unit2[None,:,:]+(2*amp)*cross+power.T[:,None,:],axis=2)
                    periods=GRID[idx]
                    hit=abs(periods/period-1)<=.02
                    alias=(abs(periods/Y-1)<=.02)&~hit
                    for j,key in enumerate(names):
                        j0=names.index('old')
                        gained=(hit[j]&~hit[j0]).sum()
                        lost=(~hit[j]&hit[j0]).sum()
                        assert gained-lost==hit[j].sum()-hit[j0].sum()
                        case=y[j]+amp*(A@beta[0])
                        u=idx[j,0]
                        H=np.c_[X,trial[u]]
                        z=np.linalg.lstsq(H,case,rcond=None)[0]
                        direct=H@z-X@np.linalg.lstsq(X,case,rcond=None)[0]
                        close(direct@direct,np.sum((amp*unit[0,u]+base[u,:,j])**2),2.e-4)
                        change=np.linalg.lstsq(T,case,rcond=None)[0][-4:]-np.linalg.lstsq(T,y[j],rcond=None)[0][-4:]
                        close(change,amp*beta[0],1.e-6)
                        log.append(dict(source_id=s.sid,side=s.st.split,method=method,model=key,
                         days=period,radius=amp,n=COUNT,hits=hit[j].sum(),alias=alias[j].sum(),
                         fraction=hit[j].mean(),gained=gained,lost=lost,paired=(gained-lost)/COUNT,
                         max_transfer_error=amp*np.max(abs(transfer-beta))))
        if k%5==4 or k==len(stars)-1:print('Recovery',k+1,'of',len(stars),flush=True)
    store_table('injection_stars',log)
    return pd.DataFrame(log)
def summarize(data):
    out=[]
    for (method,name,d,r),a in data.groupby(['method','model','days','radius']):
        for key in ['all','blue','red']:
            v=a if key=='all' else a[a.side==key]
            if not len(v):continue
            idx=np.random.default_rng(TEST_SEED).integers(len(v),size=(BOOT,len(v)))
            lo,hi=interval(v.paired.to_numpy()[idx].mean(1))
            out.append(dict(method=method,model=name,days=d,radius=r,sample=key,
                stars=len(v),trials=v.n.sum(),hits=v.hits.sum(),fraction=v.fraction.mean(),
                delta_old=v.paired.mean(),lo=lo,hi=hi,alias=v.alias.sum(),
                gained=v.gained.sum(),lost=v.lost.sum(),better=sum(v.paired>0),worse=sum(v.paired<0)))
    z=pd.DataFrame(out)
    store_table('recovery',z)
    return z

def decision():
    e=table('transfer')
    g=e[(e.method=='median')&(e.reference=='old')&(e.model=='visits')&(e.endpoint=='gain')].set_index('sample')
    r=table('recovery')
    q=r[(r.method=='median')&(r.days==385.2)&(r.radius==600)&(r.model=='visits')].set_index('sample')
    z=table('new_cohort_summary',OBS)
    primary=z[(z.method=='median')&(z.model=='G_only')&(z['sample']=='all')].iloc[0]
    adequate=(primary['count']>=20 and min(g.loc[['blue','red'],'n'])>=5)
    d=dict(g_only=primary.verdict,contrast=primary['median'],contrast_interval=[primary.lower,primary.upper],
           size=primary['count'],min_n=adequate,rms_gain=g.at['all','median'],rms_interval=[g.at['all','lo'],g.at['all','hi']],
           primary_recovery_change=q.at['all','delta_old'],primary_recovery_interval=[q.at['all','lo'],q.at['all','hi']],
           support_pooled=bool(adequate and g.at['all','lo']>0 and q.at['all','delta_old']>=-.02),
           subgroup_checks={k:dict(n=g.at[k,'n'],median_gain=g.at[k,'median'],interval=[g.at[k,'lo'],g.at[k,'hi']],
                        change=q.at[k,'delta_old'],any_reversal=bool(g.at[k,'median']<0 or q.at[k,'delta_old']<-.02)) for k in ['blue','red']})
    dump('decision',d)
    print(d)
if __name__=='__main__':
    lock()
    z=summarize(measure(cohort(),NAMES))
    print(z[(z.method=='median')&(z.days==385.2)&(z.radius==600)].round(4).to_string(index=False),flush=True)
    if (O/'transfer.tsv').exists():decision()
