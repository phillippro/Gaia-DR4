"""External check of the field calibration on stars with the same visits.

Withhold each comparison star when estimating the nightly differences
and scatter. Split the long time gap on J0207 to distinguish an unknown
velocity zero point between plates from star-to-star nightly scatter.
"""
from sloan_field import *
from scipy.optimize import nnls
def fit():
    data=rows('plate69')+rows('apctrlc68')
    orders=[];blocks=[];cal=[];checks=[]
    for k in (*EXT,'w23'):
        g=[r for r in rd(OUT/'sdss_field_visits.csv')if r['key']==k]
        n=len(g)
        d=defaultdict(dict)
        for r in data:
            i=next((i for i,z in enumerate(g)if z['plate']==r['plate']and z['mjd']==r['mjd']),None)
            if i is None or r['apogee_id']==g[0]['apogee_id']or not quality(r,'main'):continue
            d[r['apogee_id']][i]=r
        gr=np.array([r['plate']for r in g])
        H=np.eye(n)[1:]-np.eye(n)[0]
        ref=[b for b,a in d.items()if len(a)==n]
        tests=[('all',np.arange(n))]
        if k=='w11':
            tests.extend([('first',np.arange(3)),('last',np.arange(3,6))])
        for subset,ix in tests:
            ids=sorted(b for b,a in d.items()if set(ix)<=set(a))
            t=len(ix);pairs=list(combinations(range(t),2));D=np.array([np.eye(t)[j]-np.eye(t)[i]for i,j in pairs])
            tag=(gr[ix]!=gr[ix[0]]).astype(float)
            late=(D@tag)**2
            tmpl=np.column_stack([np.abs(D),late])if np.any(late)else abs(D)
            ds={b:np.array([[float(a[i]['vhelio']),float(a[i]['vrelerr'])]if i in a else [np.nan,np.nan]for i in ix])for b,a in d.items()}
            src=g[0]['apogee_id']
            ds[src]=np.array([[float(g[i]['vhelio']),float(g[i]['vrelerr'])]for i in ix])
            vals=list(ds);Y=np.stack([ds[b]for b in vals])
            h=H if t==n else np.eye(t)[1:]-np.eye(t)[0]
            a0=[];a1=[]
            for i,j in pairs:
                a0.append(Y[:,j,0]-Y[:,i,0]);a1.append(np.hypot(Y[:,i,1],Y[:,j,1]))
            a0=np.array(a0);a1=np.array(a1)
            results=defaultdict(list)
            for b in [src]+ids:
                i=vals.index(b)
                keep=np.ones(len(vals),dtype=bool);keep[[i,-1]]=False
                y=a0[:,keep];err=a1[:,keep]
                count=np.isfinite(y).sum(1)
                if count.min()<4:continue
                v=np.nanmedian(y,axis=1)
                dev=abs(y-v[:,None])
                scale=1.4826*np.nanmedian(dev,axis=1)
                W=np.sqrt(count)/(1.2533*scale);W/=W.mean()
                lo=np.zeros(len(pairs));hi=lo+1.
                for step in range(29):
                    x=.5*(lo+hi)
                    q=1.4826*np.nanmedian(dev/np.sqrt(err**2+2.*x[:,None]**2),axis=1)>1.
                    lo=np.where(q,x,lo);hi=np.where(q,hi,x)
                w=np.linalg.pinv(D*W[:,None])@(W*v)
                obs=Y[i,:,0]-w
                alt=np.sqrt(nnls(W[:,None]*abs(D),2.*W*hi**2)[0])
                opt=np.sqrt(nnls(W[:,None]*tmpl,2.*W*hi**2)[0])
                s=opt[-1]if len(opt)>t else 0.
                if b==src and subset=='all':
                    for j in range(t):
                        cal.append(dict(key=k,i=j,offset=w[j],floor=max(.03,np.median(hi)),
                                night=max(.03,alt[j]),correlated=max(.03,opt[j]),season=tag[j]*s,
                                controls=len(ids),plate=gr[j],offset_max=max(abs(D@w-v))))
                f=max(.03,np.median(hi));e=Y[i,:,1]
                for q,err0,F in [('reported',np.zeros(t),0.),('common',np.full(t,f),0.),
                                ('night',np.maximum(.03,alt),0.),('season',np.maximum(.03,opt[:t]),s)]:
                    C=np.diag(e*e+err0**2)+F*F*np.outer(tag,tag)
                    r=Y[i,:,0] if q=='reported'else obs
                    u=h@r;C0=h@C@h.T
                    z=u@np.linalg.solve(C0,u)
                    res=dict(key=k,subset=subset,model=q,n=t,object=b,target=int(b==src),floor=f,term=F,
                         range=np.ptp(r),error=np.median(e),X2=z,p=chi2.sf(z,t-1))
                    results[q].append(res);orders.append(res)
            for q,U in results.items():
                t0=U[0];assert t0['target']
                score=np.array([r['X2']for r in U[1:]]);n0=len(score)
                match=np.array([.5<=r['error']/t0['error']<=2. for r in U[1:]])
                for test,idx in [('all',np.ones(n0,dtype=bool)),('error',match)]:
                    scores=score[idx];N=len(scores);above=sum(scores>=t0['X2'])
                    checks.append(dict(key=k,subset=subset,model=q,test=test,n=t,controls=N,ge=above,
                       upper_rank=(above+1.)/(1.+N),expected=chi2.median(t-1),
                       median=np.median(scores)if N else '',fraction05=np.mean(scores>=chi2.isf(.05,t-1))if N else '',
                       X2=t0['X2'],p=t0['p'],floor=t0['floor'],season=t0['term']))
            print(k,subset,len(ids),flush=True)
    summary('external_stars',orders);summary('external_ranks',checks);summary('external_scale',cal)
if __name__=='__main__':fit()
