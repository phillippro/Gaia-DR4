"""Fixed-centre Ca II emission test on barycentric, normalized DR4 spectra."""
from astropy.io.votable import parse_single_table
from common import *
wave=846.+.025*np.arange(961)
def search(samples,z,width):
    # Constant weight within each spectrum prevents flux-dependent pixel weights.
    centers=(1+z)*np.array([850.036,854.444])
    x=np.sum([np.exp(-.5*((wave-c)/(c*width/299792.458/2.35482))**2) for c in centers],axis=0)
    base=np.stack([np.ones(len(x)),wave-858],axis=1)
    num=den=var=0.
    residuals=[]
    for y,e in samples:
        b=np.isfinite(y+e)&(e>0)
        B=base[b]
        X=x[b]-B@np.linalg.lstsq(B,x[b],rcond=None)[0]
        Y=y[b]-B@np.linalg.lstsq(B,y[b],rcond=None)[0]
        w=np.median(e[b])**-2
        num+=w*(X@Y)
        den+=w*(X@X)
        var+=w*w*np.sum((X*e[b])**2)
        residuals.append((np.where(b)[0],X,Y,w))
    amp=num/den
    out=dict(amp=amp,pixel=np.sqrt(var)/den)
    for size in (10,20,40):
        v=0
        for ii,X,Y,w in residuals:
            u=w*X*(Y-amp*X)
            v+=np.sum(np.bincount(ii//size,weights=u)**2)
        out['block'+str(size)]=np.sqrt(v)/den
    out['se']=max(out[k] for k in ['pixel','block10','block20','block40'])
    return out
def main():
    rows=[];summary=[]
    for n,(sid,_,z,short) in SNe.items():
        d=parse_single_table(f'inputs/{short}_epoch.xml').to_table()
        samples=[]
        for row in d:
            assert row['source_id']==sid
            tid=int(row['transit_id'])
            y,e=[np.ma.asarray(row[k],float).filled(np.nan) for k in ('flux','flux_error')]
            method=int(row['normalisation_method'])
            flag=bool(row['is_contaminated'])
            t=phase(float(row['obs_time_rv'])+55197,n)
            ok=not flag and method==3
            rows.append(dict(name=n,tid=tid,t=t,flag=flag,method=method,use=ok,
                             good=np.sum(np.isfinite(y+e)&(e>0)),median_error=np.nanmedian(e)))
            if ok: samples.append((y,e))
        for width in (300,1000,2000):
            test=search(samples,z,width)
            loo=[search(samples[:i]+samples[i+1:],z,width)['amp'] for i in range(len(samples))]
            summary.append(dict(name=n,N=len(samples),fwhm=width,**test,
                                omit_min=min(loo),omit_max=max(loo)))
    pd.DataFrame(rows).to_csv('results/rvs_epochs.csv',index=False)
    d=pd.DataFrame(summary)
    d.to_csv('results/rvs_test.csv',index=False)
    print(d.round(3).to_string(index=False))
if __name__=='__main__':main()
