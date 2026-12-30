"""Diagnostics only. Model selection uses the joint orbital model, not these fits."""
from segment_gls import *
from scipy.linalg import helmert
def summarize(t,y,C,name):
    t=t-2460230.
    V=C+np.eye(len(t))*80.**2
    L=np.linalg.cholesky(V)
    def whiten(A):return solve_triangular(L,A,lower=True)
    def fit(p):
        ph=TAU*t/p
        A=whiten(np.column_stack((np.ones(len(t)),np.cos(ph),np.sin(ph))))
        u=whiten(y)
        b=np.linalg.lstsq(A,u,rcond=None)[0]
        chi=np.sum((u-A@b)**2)
        return chi,b,np.linalg.inv(A.T@A)
    f=fit(171.11);a,b=f[:2];period=365.25/2.
    m,e=np.arctan2(b[2],b[1])%TAU,np.hypot(*b[1:])
    probes=np.linspace(1./204.,1./142.,581)
    chi,p=min((fit(1/x)[0],1/x) for x in probes)
    H=helmert(len(t))
    Z=H@C@H.T
    P=H.T@H
    return dict(data=name,epochs=len(y),rms=float(y.std()),med_se=float(np.median(np.sqrt((P@C@P).diagonal()))),
        span=np.ptp(t),K171=e,Kcos=b[1],Ksin=b[2],phase_days=m/TAU*171.11,pmin=p,chi171=a,chi_halfyear=fit(period)[0],
        chi_best=chi,proxy_jitter=80.,eigmin=np.linalg.eigvalsh(Z)[0])
def main():
    ref=np.loadtxt(D/'published.dat').T
    res=[summarize(ref[0],ref[1],np.diag(ref[2]**2),'pub')];allseries={}
    allseries['pub']=(ref[0],ref[1])
    tags=['seg90']+['segBT'+t for t in ('','17','19','97','78','spin','short','long','colour','soft','hold1','hold2','hold3')]
    tests=[];dif=[];seq=[];diag=[]
    for name in tags:
        notes,r=compress(name,True)
        tests.append(notes)
        _,t,y,C=compress(name)
        assert np.linalg.eigvalsh(C).min()>0
        q=summarize(t,y,C,name);res.append(q)
        allseries[name]=(t,y)
        if name.startswith('segBT'):
            seq+=r
            if 'hold' not in name:
                data=inputs(name)[1];q['nseg']=len(data)
                if name=='segBT':
                    response=np.array([float(a['response']) for a in data if a['response']])
                    q.update(nresp=len(response),q01=np.quantile(response,.01),q99=np.quantile(response,.99),median=np.median(response))
                    for h in range(21):
                        sub=[a for a in data if int(a['h'])==h]
                        if not sub:continue
                        diag.append(dict(h=h,count=len(sub),shift=np.median(column(sub,'shift')),
                             se=np.median(column(sub,'shift_err')),sn=np.median(column(sub,'significance')),
                             med=1000.*np.std(column(sub,'shift')),residual=np.median(column(sub,'resid'))))
        if 'hold' not in name:assert len(t)==22
        print(name,len(y),notes['nseg'],round(q['med_se']),round(q['K171']),round(q['phase_days'],1),round(q['pmin'],1),round(q['chi_halfyear']-q['chi171'],1))
    for a,b in [('seg90','pub'),('segBT','pub'),('segBT','seg90'),('segBTshort','segBTlong')]+[(k,'segBT') for k in tags[2:] if 'hold' not in k]:
        t,x=allseries[a];s,y=allseries[b]
        i,j=np.where(abs(t[:,None]-s)<.1)
        n=len(i)
        assert n==(21 if b=='pub' else 22)
        u=x[i]-x[i].mean();v=y[j]-y[j].mean()
        dif.append(dict(first=a,second=b,n=n,r=np.corrcoef(u,v)[0,1],rms=np.std(u-v),
               slope=u@v/(v@v),abs_med=np.median(abs(u-v))))
    save('bt_reduction.csv',tests);save('bt_nights.csv',seq);save('bt_chips.csv',diag)
    save('../results/cd_templates.csv',res);save('../results/cd_overlap.csv',dif)
if __name__=='__main__':main()
