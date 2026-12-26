"""Add circular motion to the observed visits, then repeat the blind period scan."""
from resample import *
COUNT=512
RADII=(300.,600.)
RSEED=385202612

def directions(rng,n):
    node,phase=rng.uniform(0.,2*np.pi,(2,n))
    ci=rng.uniform(-1.,1.,n)
    c,s=np.cos(node),np.sin(node)
    cp,sp=np.cos(phase),np.sin(phase)
    b=np.stack([s*cp+c*ci*sp,c*cp-s*ci*sp,
                -s*sp+c*ci*cp,-c*sp-s*ci*cp],axis=1)
    close(np.linalg.svd(b.reshape(-1,2,2),compute_uv=False),np.c_[np.ones(n),abs(ci)],1.e-11)
    return b

def inject(p,names):
    rng=np.random.default_rng(RSEED)
    B=np.array([[fit(p,m,k,p.train,p.test) for k in names] for m in range(2)])
    log=[]
    for k,i in enumerate(np.r_[p.test,p.tau]):
        s=p.stars[i]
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
            for m,method in enumerate(METHODS):
                y=s.y[:,m]-s.corr(B[m])
                base=qt@y.T
                power=np.sum(base**2,axis=1)
                cross=np.einsum('ijk,jkl->lij',unit,base)
                # An additive correction fixed outside the test star is independent
                # of the injected coefficients, even in an ill-conditioned basis.
                T=np.c_[X,A]
                inv=np.linalg.pinv(T)[-4:]
                transfer=(inv@(A@beta.T)).T
                close(transfer,beta,1.e-8)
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
                        log.append(dict(source_id=s.sid,split=s.st.split,method=method,name=key,
                         days=period,radius=amp,n=COUNT,hits=hit[j].sum(),alias=alias[j].sum(),
                         fraction=hit[j].mean(),gained=gained,lost=lost,paired=(gained-lost)/COUNT,
                         max_transfer_error=amp*np.max(abs(transfer-beta))))
        if k%5==4 or i==p.tau:
            print('Blind recovery',k+1,'stars',flush=True)
    save('injection_stars',log)
    return pd.DataFrame(log)

def summarize(df):
    idx=np.random.default_rng(RSEED+1).integers(25,size=(BOOT,25))
    report=[]
    archive=load('old_recovery')
    for (method,name,d,r),f in df.groupby(['method','name','days','radius']):
        t=f[f.split=='test']
        q=f[f.split=='target'].iloc[0]
        assert len(t)==25 and t.source_id.nunique()==25 and q.source_id==TAU
        up=t.paired.to_numpy()
        l,h=interval(up[idx].mean(1))
        if name in ['old','raw']:
            o=archive[(archive.method==method)&(archive.days==d)&(archive.alpha_uas==r)].iloc[0]
            label='cal' if name=='old' else 'raw'
            assert t.hits.sum()==o[label+'_hit'] and q.hits==o['tau_'+label]
        report.append(dict(method=method,name=name,days=d,radius=r,stars=len(t),n=t.n.sum(),
          hits=t.hits.sum(),fraction=t.fraction.mean(),delta_old=up.mean(),lo=l,hi=h,
          alias=t.alias.sum(),better=sum(up>0),worse=sum(up<0),gained=t.gained.sum(),
          lost=t.lost.sum(),tau_n=q.n,tau_hits=q.hits,tau_fraction=q.fraction,
          tau_delta_old=q.paired,tau_alias=q.alias,tau_gained=q.gained,tau_lost=q.lost))
    save('recovery',report)
    print(pd.DataFrame(report).query('days==385.2 and radius==600')[['method','name','hits','fraction','delta_old','lo','hi','tau_hits','tau_delta_old']].round(5).to_string(index=False),flush=True)

if __name__=='__main__':
    ch=lock()['best']
    summarize(inject(Pool().stats(cv=False),list(dict.fromkeys(['raw','old',ch,'orbit_visits']))))

