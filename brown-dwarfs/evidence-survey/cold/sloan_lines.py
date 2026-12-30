"""Compare the independent detector shifts with the catalogue differences.

Each pairwise velocity has a forward and reverse estimate. Differences
on cycles are diagnostic of asymmetric line shapes or template changes.
Retain exactly one velocity per visit in later likelihoods.
"""
from sloan_pixels import *
from sloan_data import rows,save
def data():
    G=defaultdict(list)
    for r in rows('newv69'):
        if r['plate']in ('6563','9514','8975','9906','8569','9287','5752'):
            k={'6563':'w11','9514':'w11','8975':'w32','9906':'w28','8569':'lp465',
               '9287':'futau','5752':'w23'}[r['plate']]
            G[k].append(r)
    return {k:sorted(x,key=lambda r:r['mjd'])for k,x in G.items()}
def check():
    G=data()
    d=[];out=[];checks=[];spectra=[];injs=[];parts=[]
    known={(r['mask'],int(r['first']),int(r['second'])):float(r['measured'])for r in rd(OUT/'sdss_velocities.csv')}
    for key,v in G.items():
        n=len(v);bank={(i,j):load(r,j)for i,r in enumerate(v)for j in range(3)}
        print('field',key,'visits',n,flush=True)
        for mask in ('main','width','broad','clean'):
            A=[];D=[];W=[];K=[]
            for i,j in combinations(range(n),2):
                meta=dict(key=key,mask=mask,i=i,j=j,mjd0=v[i]['mjd'],mjd1=v[j]['mjd'])
                cat=float(v[j]['vhelio'])-float(v[i]['vhelio'])
                def estimate(a,b,k,shift=0.,detail=False):
                    total=[]
                    for o in range(3):
                        block=pair(bank[a,o],bank[b,o],k,shift)
                        if detail and len(block)>=3:parts.append(dict(**meta,order=o,first=a,second=b,**combine(block)))
                        total+=block
                    if len(total)<3:return None
                    assert all(r['check']for r in total)
                    return combine(total)
                f=estimate(i,j,mask,detail=True);b=estimate(j,i,mask,detail=True)
                if f is None or b is None:
                    checks.append(dict(**meta,ok=0))
                    continue
                x=.5*(f['dv']-b['dv']);h=.5*(f['dv']+b['dv'])
                if key=='w23':assert abs(x-known[mask,i,j])<1.e-6
                error=max(f['sigma'],b['sigma'],f['scatter'],b['scatter'],abs(h))
                row=dict(**meta,cat=cat,value=x,diff=x-cat,asym=h,scatter=error,left=f['blocks'],right=b['blocks'])
                d.append(row);checks.append(dict(**meta,ok=1))
                D.append(x);A.append(np.eye(n)[j]-np.eye(n)[i]);W.append(1./max(error,.03));K.append(row)
                if mask=='main' and i==0 and j==n-1:
                    for a in (-1.5,1.5):
                        u=estimate(i,j,mask,a);s=estimate(j,i,mask,-a)
                        if u is None or s is None:continue
                        dv=.5*(u['dv']-s['dv'])-x
                        injs.append(dict(**meta,injected=a,measured=dv,error=dv-a))
            if len(A)<n-1 or np.linalg.matrix_rank(A)<n-1:continue
            A=np.array(A);W=np.array(W);D=np.array(D)
            z=np.linalg.lstsq(A*W[:,None],D*W,rcond=None)[0]
            assert abs(z.mean())<1.e-8
            resid=D-A@z
            for row,res in zip(K,resid):row['residual']=res
            cat=np.array([float(r['vhelio'])for r in v]);cat-=cat.mean()
            rms=lambda x:np.linalg.norm(x)/np.sqrt(len(x))
            out.append(dict(key=key,mask=mask,n=n,edges=len(A),complete=int(len(A)*2==n*(n-1)),
                rms=rms(D-A@cat),rms_res=rms(resid),df=len(A)-n+1,worst=max(abs(resid)),cat_span=np.ptp(cat),
                fitted_span=np.ptp(z),delta=max(abs(z-cat)),asym=max(abs(r['asym'])for r in K),
                scatter=np.median([r['scatter']for r in K])))
            for i,x in enumerate(v):
                spectra.append(dict(key=key,mask=mask,i=i,mjd=x['mjd'],velocity=z[i],published=cat[i],
                    change=z[i]-cat[i]))
            print(key,mask,len(A),'RMS',rms(resid),'catalogue',np.ptp(cat),'estimate',np.ptp(z),flush=True)
    for f,s in [('line_pairs',d),('line_checks',checks),('line_detectors',parts),('line_shifts',spectra),
                ('line_fit',out),('line_injections',injs)]:
        save(OUT/('sdss_'+f+'.csv'),s,list(dict.fromkeys(k for r in s for k in r)))
if __name__=='__main__':check()
