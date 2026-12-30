"""Negative-time and external control checks. No discovery p-values are assigned."""
from phot import *
from scipy.special import stdtr
from scipy.optimize import minimize
from scipy.stats import t as tdist
from collections import Counter
def window(a,t0):
    t,f,x,e=a
    p=(t>=t0+40)&(t<t0+52)
    n=(t>=t0-40)&(t<t0+15)
    field=np.intersect1d(f[p],f[n])
    p&=np.isin(f,field); n&=np.isin(f,field)
    if p.sum()<4 or n.sum()<10:return
    weights=p/e**2
    weights/=weights.sum()
    for s in field:
        j=n&(f==s)
        weights[j]=-weights[f==s].sum()*e[j]**-2/(e[j]**-2).sum()
    assert abs(weights.sum())<1e-12
    delta=weights@x*U
    err=np.sqrt((weights**2)@(e**2))*U
    js=np.flatnonzero(n|p)
    dt=abs(t[js,None]-t[js])
    g=SET['kernels']['archive']
    K=g['sigma']**2*np.exp(-dt/g['tau'])+g['colour']**2*np.exp(-dt/g['tc'])
    ns=np.floor(t[js]+.5)
    K+=.007**2*(ns[:,None]==ns)
    noise=np.sqrt(weights[js]@K@weights[js]*U**2+err**2)
    return dict(origin=int(t0),n=int(n.sum()),m=int(p.sum()),common='+'.join(field),delta=delta,err=err,sigma=noise,z=delta/noise)
def history():
    data=[r for r in rows('history.csv') if r['band']=='r']
    t=np.array([float(r['t']) for r in data]);f=np.array([r['field'] for r in data])
    val=np.array([float(r['f']) for r in data]);err=np.array([float(r['e']) for r in data])
    a=(t,f,val,err)
    out=[window(a,0)]
    for t0 in np.arange(int(t.min())+40,int(t.max())-51):
        if t0+52>=-190 and t0-40<=190:continue
        row=window(a,t0)
        if row is not None:out.append(row)
    write('history_contrasts.csv',out)
    tr=out[1:]
    z=np.array([r['z'] for r in tr])
    return dict(in_window=out[0],number=len(tr),largest=max(tr,key=lambda r:r['delta']),
        min_z=z.min(),max_z=z.max(),mean=z.mean(),rms=np.sqrt((z*z).mean()),n_r=len(t),
        n_beyond=int(sum(r['delta']>=out[0]['delta'] for r in tr)))
def controls():
    a=rows('pit_data.csv')
    def info(label):
        v=[r for r in a if r['split']==label]
        z=np.array([float(r['z']) for r in v])
        ids=np.array([r['source_id'] for r in v])
        x=Counter(ids)
        w=np.array([1./(x[k]*len(x)) for k in ids])
        s=np.sqrt(w@(z*z))
        rec=dict(split=label,n=len(z),sources=len(x),rms=s,mean=w@z,lo=z.min(),hi=z.max(),
                cov95=w@(abs(z)<1.95996398454),left=w@(z<-1.95996398454))
        return z,ids,w,rec
    x,_,w,r=info('train');y,ids,wy,s=info('test')
    def loss(a):
        df,scale=np.exp(a)
        return -w@tdist.logpdf(x,df,scale=scale)
    fit=minimize(loss,np.log([12.,1.]),method='Nelder-Mead',options=dict(fatol=1e-12,xatol=1e-8))
    assert fit.success
    df,scale=np.exp(fit.x)
    r['df']=df;r['scale']=scale
    s['test_log_gain']=wy@(tdist.logpdf(y,df,scale=scale)+.5*y*y+.5*np.log(2*np.pi))
    write('controls.csv',[r,s])
    models=[]
    for source in ['smooth_base','predictions_binary','predictions_wide_binary']:
        if not (RES/(source+'.csv')).exists():continue
        for a in rows(source+'.csv',RES):
            if a['case'] not in ('nominal','G50'):continue
            z=ndtri(float(a['tail']))
            lp=float(a['logp'])
            adj=tdist.logpdf(z,df,scale=scale)+.5*z*z+.5*np.log(2*np.pi)
            models.append(dict(name=a['name'],case=a['case'],tail=float(a['tail']),z=z,n_below=int(np.sum(y<=z)),
                    sources_below=len(np.unique(ids[y<=z])),empirical=wy@(y<=z),
                    model_logp=lp,calibrated_logp=lp+adj,student_cdf=stdtr(df,z/scale)))
    write('calibration.csv',models)
    return r,s
def visits():
    ev=Event()
    records=[]
    for j in ev.gt:
        ts,w=ev.gt[j]
        tr=[a for a in rows('transits.csv') if a['visit']==ev.ids[j]]
        f=np.array([float(r['g']) for r in tr]);e=np.array([float(r['g_e']) for r in tr])
        ratio=10**(-.4*(25.7189-19))
        assert np.isclose(w@f*ratio,ev.flux[j],rtol=2.e-8)
        rec=dict(visit=ev.ids[j],day=ev.t[j],n=len(ts),flux=ev.flux[j]*U,error=ev.e[j]*U,
              transit_chi2=np.sum(((f-w@f)/e)**2))
        records.append(rec)
    write('visits.csv',records)
    r={a['visit']:a for a in records}
    x=r['34'];y=r['35'];h=y['flux']/x['flux']
    return dict(before=x['flux'],rise=y['flux'],visit_error=y['error'],brightening=h-1,
                change_error=np.hypot(y['error'],h*x['error'])/x['flux'])
if __name__=='__main__':
    hist=history()
    info=visits()
    c=controls()
    print(hist,info,c)
    (RES/'calibration.json').write_text(json.dumps(dict(history=hist,visits=info),indent=2)+'\n')
