"""Analysis with supplied tables. Only Python, NumPy and pandas required."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
from prepare import ROOT,D,TAU,METHODS,ROWS,P,read

OUT=ROOT/'results'
Y=365.25
GRID=np.unique(np.r_[1/np.linspace(.001,.01,721),Y+np.arange(-60,61)/20])
CASES=('raw','external','constant')
TRIALS=10000
SEED=1070032
FIXED=np.array([*P,365.25,128.])
assert len(GRID)==842


def load(k,folder=D):
    return read(folder/(k+'.tsv'))


def save(k,data):
    OUT.mkdir(exist_ok=True)
    pd.DataFrame(data).to_csv(OUT/(k+'.tsv'),index=False,sep='\t',float_format='%.14g')


def close(x,y,tol=1e-6):
    np.testing.assert_allclose(x,y,rtol=1.e-8,atol=tol)


def rms(a):
    return np.sqrt(np.mean(a*a,axis=0))


def project(x):
    q,r=np.linalg.qr(x,mode='reduced')
    assert np.min(abs(r.diagonal(axis1=-2,axis2=-1)))>1.e-9
    return q


def wave(tbl,periods):
    ang=(2*np.pi*Y/np.asarray(periods)[:,None])*tbl.year_offset.to_numpy()
    xy=tbl[['east','north']].values
    return np.stack([a*xy[:,j] for a in (np.cos(ang),np.sin(ang)) for j in (0,1)],axis=-1)


def offsets(st,m):
    return np.array([0.,st[m+'_prediction'],st[m+'_constant']])


def measure(sample=None,V=None):
    sample=load('sample') if sample is None else sample
    V=load('visits') if V is None else V
    rows=[]
    peaks=[]
    diagrams=[]
    for _,st in sample.iterrows():
        sid=st.source_id
        a=V[V.source_id==sid]
        X=a[ROWS].values
        q5=project(X)
        res5=np.eye(len(a))-q5@q5.T
        col=np.ones(len(a))
        F=np.column_stack([a['median'],a['weighted'],col])
        U=res5@F
        orb=wave(a,np.r_[FIXED,GRID])
        Q=project(res5@orb)
        # Part of an injected AL constant that the four added columns fit.
        coef=Q.transpose(0,2,1)@U
        ss=np.sum(coef**2,axis=1)
        eta=ss[:,2]/(U[:,2]@U[:,2])
        assert np.all((eta>=0.)&(eta<=1.+1.e-8))
        for mi,m in enumerate(METHODS):
            off=offsets(st,m)
            z=U[:,mi,None]-U[:,2,None]*off
            phi=coef[:,:,mi,None]-coef[:,:,2,None]*off
            sq=np.sum(phi*phi,axis=1)
            vals=np.sqrt(sq/len(a))
            gain=sq/np.sum(z*z,axis=0)
            assert np.all((gain>=0.)&(gain<=1.+1.e-8))
            for j,p in enumerate(FIXED):
                # Independent unprojected least squares in the same coordinates.
                xx=np.column_stack([X,orb[j]])
                y=F[:,mi,None]-off
                b=np.linalg.lstsq(xx,y,rcond=None)[0]
                v=y-xx@b
                close(rms(z-v),vals[j])
                close(1.-(rms(v)/rms(z))**2,gain[j])
                close(xx.T@v,0.,2.e-5)
                direction=coef[j,:,2]
                qd=direction@direction
                uc=coef[j,:,mi]
                row=dict(source_id=sid,split=st.split,method=m,days=p,N=len(a),groups=a.group.nunique(),
                     G=st.phot_g_mean_mag,color=st.bp_rp,ruwe=st.ruwe,eta=eta[j],
                     direction_offset=direction@uc/qd,s0=uc@uc/len(a),s1=-2*direction@uc/len(a),s2=qd/len(a))
                for i,key in enumerate(CASES):
                    row[key+'_rms']=vals[j,i]
                    row[key+'_gain']=gain[j,i]
                    row[key+'_plx_shift']=b[ROWS.index('pf'),i]-np.linalg.lstsq(X,y[:,i],rcond=None)[0][ROWS.index('pf')]
                    row[key+'_alpha']=np.linalg.norm(b[-4:,i].reshape(2,2),ord=2)
                    row[key+'_five']=rms(z[:,i])
                    row[key+'_nine']=rms(v[:,i])
                    close(vals[j,i]**2,row['s0']+off[i]*(row['s1']+off[i]*row['s2']))
                rows.append(row)
            keep=slice(len(FIXED),None)
            spectrum=gain[keep]
            peak=dict(source_id=sid,split=st.split,method=m)
            for i,key in enumerate(CASES):
                imax=spectrum[:,i].argmax()
                peak[key+'_peak']=GRID[imax]
                peak[key+'_power']=spectrum[imax,i]
                peak[key+'_near']=int(abs(GRID[imax]-Y)<=30.)
                peak[key+'_annual']=int(abs(GRID[imax]-Y)<=.02*Y)
            peaks.append(peak)
            diagrams.append(pd.DataFrame(dict(source_id=sid,split=st.split,method=m,days=GRID,
                         eta=eta[keep],raw=spectrum[:,0],external=spectrum[:,1],constant=spectrum[:,2],
                         raw_rms=vals[keep,0],external_rms=vals[keep,1],constant_rms=vals[keep,2])))
    f=pd.DataFrame(rows)
    p=pd.DataFrame(peaks)
    ref=load('reference_search').query('period_d==385.2')
    for m in METHODS:
        h=f[(f.source_id==TAU)&(f.method==m)&(f.days==385.2)].iloc[0]
        j=p[(p.source_id==TAU)&(p.method==m)].iloc[0]
        r=ref[ref.method==m].iloc[0]
        close([h.external_gain,j.external_peak,j.external_power],[r.power,r.peak_d,r.peak_power])
    save('fixed',f)
    save('peaks',p)
    curves=pd.concat(diagrams,ignore_index=True)
    median=curves[curves.split=='test'].groupby(['method','days'],sort=True)[
        ['eta','raw','external','constant','raw_rms','external_rms','constant_rms']].median().reset_index()
    save('spectra',median)
    print('Verified all fixed-period fits, both archived periodogram maxima and all scan responses.',flush=True)
    return f,p


def sign(k,n):
    return min(1.,2*sum(math.comb(n,i) for i in range(min(k,n-k)+1))/2**n)


def describe(x,xx):
    k=int((x>0).sum()); n=int((x!=0).sum())
    lo,hi=np.quantile(xx,[.025,.975])
    return dict(median=np.median(x),positive=k,trials=n,p_sign=sign(k,n),lower=lo,upper=hi)


def summarize():
    d=load('fixed',OUT)
    s=load('sample').query("split=='test'").reset_index(drop=True)
    peak=load('peaks',OUT).query("split=='test'")
    train=load('bootstrap')
    assert len(s)==25 and len(train)==TRIALS
    assert set(s.source_id).isdisjoint(load('training').source_id)
    rng=np.random.default_rng(SEED)
    rep=rng.integers(len(s),size=(TRIALS,len(s)))
    def boot(x):
        return np.median(np.take_along_axis(x,rep,axis=1),axis=1)
    summary=[]
    perstar=[]
    counts=[]
    for m in METHODS:
        tb=train[[m+'_'+k for k in ('intercept','G','color')]].values
        X=np.column_stack([np.ones(len(s)),s.phot_g_mean_mag-3.31,s.bp_rp-1.045])
        for key in ('external','constant'):
            off=tb@X.T if key=='external' else np.broadcast_to(train[m+'_median'].values[:,None],rep.shape)
            yy={}
            zz={}
            for period in FIXED:
                a=d[(d.method==m)&(d.days==period)].set_index('source_id').loc[s.source_id]
                x=(a.raw_rms-a[key+'_rms']).values
                val=a.s0.values+off*(a.s1.values+off*a.s2.values)
                assert val.min()>-1.e-8
                xb=a.raw_rms.values-np.sqrt(np.maximum(val,0))
                yy[period]=x
                zz[period]=xb
                summary.append(dict(method=m,correction=key,endpoint=str(period),
                               before=np.median(a.raw_rms),after=np.median(a[key+'_rms']),
                               eta=a.eta.median(),**describe(x,boot(xb))))
            def contrast(t):
                return t[P[1]]-.5*(t[P[0]]+t[P[2]])
            dif=contrast(yy)
            summary.append(dict(method=m,correction=key,endpoint='contrast',**describe(dif,boot(contrast(zz)))))
            for j,sid in enumerate(s.source_id):
                perstar.append(dict(source_id=sid,method=m,correction=key,G=s.phot_g_mean_mag.iloc[j],
                      ruwe=s.ruwe.iloc[j],delta160=yy[160.][j],delta385=yy[385.2][j],
                      delta642=yy[642.][j],contrast=dif[j]))
        z=peak[peak.method==m]
        for key in ('external','constant'):
            for f in ('near','annual'):
                raw=z['raw_'+f].values
                corr=z[key+'_'+f].values
                k1=int(((raw==1)&(corr==0)).sum())
                k2=int(((raw==0)&(corr==1)).sum())
                counts.append(dict(method=m,correction=key,band=f,raw=int(raw.sum()),corrected=int(corr.sum()),
                                  out_of_band=k1,into_band=k2,paired_p=sign(k1,k1+k2)))
    save('summary',summary)
    save('contrasts',perstar)
    save('counts',counts)
    print(pd.DataFrame(summary).round(4).to_string(index=False),flush=True)
    print(pd.DataFrame(counts).to_string(index=False),flush=True)


def heldout():
    v=load('visits')
    folds=load('folds')
    sample=load('sample')
    reference=load('reference_test')
    target=load('reference_target')
    new=[]
    for sid,star in sample.set_index('source_id').iterrows():
        a=v[v.source_id==sid]
        x=a[ROWS].to_numpy()
        raw=folds[folds.source_id==sid]
        groups=np.unique(a.group)
        F=raw[['median','weighted']].to_numpy().reshape(len(groups),len(x),2)
        assert np.array_equal(raw.transit_id.to_numpy().reshape(len(groups),len(x)),np.broadcast_to(a.transit_id.values,F.shape[:2]))
        assert np.array_equal(raw.held_out.to_numpy().reshape(len(groups),len(x)),np.broadcast_to(groups[:,None],F.shape[:2]))
        B=np.zeros((len(P)+1,len(x),3))
        for k,W in enumerate([x]+[np.c_[x,H] for H in wave(a,P)]):
            for j,g in enumerate(groups):
                test=a.group.to_numpy()==g
                z=np.column_stack([F[j],np.ones(len(x))])
                beta,_,rank,_=np.linalg.lstsq(W[~test],z[~test],rcond=None)
                assert rank==W.shape[1]
                B[k,test]=z[test]-W[test]@beta
        for mi,m in enumerate(METHODS):
            off=offsets(star,m)
            r=B[:,:,mi,None]-B[:,:,2,None]*off
            cv=np.sqrt(np.mean(r*r,axis=1))
            if sid!=TAU:
                ref=reference[(reference.source_id==sid)&(reference.method==m)].iloc[0]
                close(cv[0,:2],[ref.base,ref.corrected],1.e-4)
            else:
                ref=target[(target.method==m)&(target.period_d==P[1])].iloc[0]
                close(cv[[0,2],1],[ref.base,ref.corrected],1.e-4)
            for k,p in enumerate(P,1):
                row=dict(source_id=sid,split=star.split,method=m,days=p)
                for i,key in enumerate(CASES):
                    row[key+'_base']=cv[0,i]
                    row[key+'_orbit']=cv[k,i]
                    row[key+'_prediction_gain']=cv[0,i]-cv[k,i]
                new.append(row)
    save('prediction',new)
    z=pd.DataFrame(new)
    for m in METHODS:
        a=z[(z.split=='test')&(z.method==m)&(z.days==P[1])]
        print(m,'Improved with orbit. Before and after offset calibration.',
              (a.raw_prediction_gain>0).sum(), (a.external_prediction_gain>0).sum(),
              'Median prediction gains',a.raw_prediction_gain.median(),a.external_prediction_gain.median(),flush=True)
    print('All prior held-out base and calibrated comparison-star RMS values match.',flush=True)


if __name__=='__main__':
    measure()
    summarize()
    heldout()

