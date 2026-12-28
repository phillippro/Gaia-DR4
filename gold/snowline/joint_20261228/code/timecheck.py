"""Conditional forward prediction for the five benchmark systems. The orbit identities were known."""
from rvfit import *
from scipy.special import logsumexp
def historical_design(train,test,fit=None):
    inst=np.unique(train['ch'])
    t0=np.mean(train['day'])
    aux=fit is not None and fit.X.shape[1]==len(inst)+2
    def X(v):
        x=(v['ch'][:,None]==inst).astype(float)
        if fit is None or fit.X.shape[1]>len(inst):x=np.c_[x,(v['day']-t0)/YEAR]
        if aux:
            act=np.zeros(len(x))
            for channel in inst:
                scope=(train['ch']==channel)&np.isfinite(train['activity'])
                if scope.sum()<10:continue
                y=train['activity'][scope]
                if mad(y)<1.e-8:continue
                sub=(v['ch']==channel)&np.isfinite(v['activity'])
                act[sub]=np.clip((v['activity'][sub]-np.median(y))/mad(y),-4,4)
            x=np.c_[x,act]
        return x
    return X(train),X(test)

def summarize(key,y,yhat,sd):
    err=y-yhat
    logl=-.5*(np.log(C*sd**2)+(err/sd)**2)
    return {key+'_rmse':np.sqrt(np.mean(err**2)),key+'_z_rms':np.sqrt(np.mean((err/sd)**2)),
         key+'_covered_95':np.mean(abs(err/sd)<1.96),key+'_mean_logscore':np.mean(logl)}

def linear(train,test,offset):
    X,U=historical_design(train,test)
    if offset:X=X[:,:-1];U=U[:,:-1]
    y=train['y']
    err=train['err']
    for j in range(4):
        coef=np.linalg.lstsq(X/err[:,None],y/err,rcond=1e-10)[0]
        jitter=max(1.5,mad(y-X@coef))
        err=np.hypot(jitter,train['err'])
    var=np.linalg.pinv((X.T/err**2)@X)
    yhat=U@coef
    sd=np.sqrt(test['err']**2+jitter**2+np.sum((U@var)*U,axis=1))
    return yhat,sd

def conditional(train,test,anchors):
    t=train['day']
    fit=Fit(train,anchors,noise(t,train['y'],train['err'],train['ch'])).solve()
    X,U=historical_design(train,test,fit)
    np.testing.assert_allclose(X,fit.X,atol=5.e-10)
    y,jac=model(test['day']-fit.t0,fit.x)
    _,J=model(fit.t,fit.x)
    K=np.column_stack([X,J])/fit.s[:,None]
    B=np.zeros((len(fit.x),K.shape[1]));B[:,X.shape[1]:]=fit.pmat
    cov=np.linalg.pinv(K.T@K+B.T@B,rcond=1.e-13)*max(1.,fit.red)
    V=np.column_stack([U,jac])
    pred=y.sum(1)+U@fit.coef
    sd=np.sqrt(test['err']**2+fit.jitter**2+np.sum((V@cov)*V,axis=1))
    return pred,sd,fit

def run():
    store=Store()
    ids=by(read(D/'california.csv'),'name')
    planets=groups(read(D/'anchors.csv'),'host')
    out=[];details=[];rv=[]
    for item in read(D/'benchmarks.tsv'):
        name=item['name'];i=int(ids[name]['star']);host=store.cal[i]['host']
        v=store.rvdata(i)
        assert item['dr4_id']==store.cal[i]['dr4']
        d=v['day']
        hold=d>=min(d)+.8*np.ptp(d)
        supported=hold&np.isin(v['ch'],np.unique(v['ch'][~hold]))
        rec=dict(name=name,host=host,task=item['task'],nights=len(d),train=sum(~hold),held=sum(hold),
            scored=sum(supported),unsupported=sum(hold&~supported),first_jd=min(d)+REF,last_jd=max(d)+REF)
        out.append(rec)
        if not supported.any():continue
        s,u=[{k:z[mask] for k,z in v.items()} for mask in (~hold,supported)]
        arr0=u['y']
        designs={}
        for key,is_offset in [('offset',True),('slope',False)]:
            pred,sd=linear(s,u,is_offset)
            rec.update(summarize(key,arr0,pred,sd))
            designs[key]=(pred,sd)
        if planets[host]:
            pred,sd,fit=conditional(s,u,planets[host])
            rec.update(summarize('orbit',arr0,pred,sd))
            rec['jitter']=fit.jitter
            rec['loggain_over_slope']=rec['orbit_mean_logscore']-rec['slope_mean_logscore']
            designs['orbit']=(pred,sd)
            rv.extend(dict(train_only=1,**row) for row in fit.report(store.cal[i]))
        for j,z in enumerate(arr0):
            row=dict(name=name,jd=u['day'][j]+REF,channel=u['ch'][j],centered_rv=z)
            for k,(p,e) in designs.items():
                row[k+'_pred']=p[j];row[k+'_sd']=e[j]
            details.append(row)
        print(host,rec['held'],rec['scored'],round(rec['slope_rmse'],2),round(rec.get('orbit_rmse',np.nan),2),flush=True)
    save(R/'future_rv.csv',details);save(R/'time_check.csv',out);save(R/'train_modes.csv',rv)
if __name__=='__main__':run()
