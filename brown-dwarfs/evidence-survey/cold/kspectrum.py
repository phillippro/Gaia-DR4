"""Gaia RVS pixel likelihood on LP 312-49 A, a separate diagnostic.

All single-transit pipeline velocities are flagged or missing. They and the
archive combined radial velocity are excluded. The independently observed
comparison spectra set a template in the published barycentric grid.
"""
from select_list import *
import hashlib,json,os
from astropy.io.votable import parse_single_table
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.special import log_ndtr,logsumexp
OUT=P/'rvs';DATA=D/'surveys'
REF=S.parent/'companion-data'
C=299792.458;WL=846.+.025*np.arange(961)
V=np.arange(-180.,140.01,.5)
AID='692611481331037952'
def meta(p,url,sid):
    return dict(file=str(p.relative_to(S.parent)),url=url,id=sid,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def pixels(sid,f):
    t=parse_single_table(f).array
    assert np.all(t['source_id']==int(sid))
    def stack(k):
        return np.ma.asarray(np.ma.vstack([np.ma.asarray(v)for v in t[k]]),dtype=float).filled(np.nan)
    y=stack('flux');e=stack('flux_error')
    assert y.shape==e.shape==(len(t),len(WL))
    m=np.isfinite(y+e)&(e>0.)&(WL>.5+846.)&(WL<869.5)
    n=m.sum(1);scale=np.nanmedian(np.where(m,e,np.nan),axis=1)
    snr=np.nanmedian(np.where(m,y,np.nan),axis=1)/scale
    good=(n>700)&(t['combined_ccds']>0)&(~t['is_contaminated'])&(t['normalisation_method']==3)
    use=good&(t['deblended_ccds']==0)
    return t,y,e,m,n,scale,snr,good,use
def template(k,info):
    r=json.loads((REF/'queries'/('std_'+k+'.json')).read_text())
    sid=r['targets'][0];p=REF/r['path']
    t,y,e,m,n,s,sn,g,u=pixels(sid,p)
    a=meta(p,r['url'],sid)
    assert u.sum()>5
    v=float(next(r['radial_velocity']for r in rd(REF/'raw'/'local_templates.csv')if r['source_id']==sid))
    w=m[u]/s[u,None]**2
    use=w.sum(0)>0.
    z=(np.where(m[u],y[u],0.)*w).sum(0)[use]/w.sum(0)[use]
    wave=WL[use]
    y0=np.interp(WL,wave,z/np.median(z))
    # Constant padding rather than extrapolation of a noisy edge.
    F=CubicSpline(WL,gaussian_filter1d(y0,.55))
    spec=F(WL[None,:]*(1.+v/C)/(1.+V[:,None]/C))
    a.update(label=k,rv=v,use=int(u.sum()),med_snr=np.median(sn[u]))
    info.append(a)
    return spec
def data(info):
    par='https://gea.esac.esa.int/data-server/data?ID=692611481331037952&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
    url='https://gea.esac.esa.int/data-server/data?ID=692611481331037952&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_SPECTRUM_RVS&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
    for f,y in [('w12RV.vot',url),('w12prv.csv',par)]:
        r=meta(DATA/f,y,AID)
        r.update(label='w12A',rv='',use='',med_snr='')
        info.append(r)
    t,y,e,m,n,s,sn,g,u=pixels(AID,DATA/'w12RV.vot')
    rv={r['transit_id']:r for r in rd(DATA/'w12prv.csv')}
    assert len(rv)==len(t)==42 and all(r['rv_validity_flag']=='false'for r in rv.values())
    rows=[]
    for j,b in enumerate(t):
        r=rv[str(b['transit_id'])]
        diff=(float(b['obs_time_rv'])-float(r['obs_time_rv']))*86400.
        assert abs(diff)<25.
        rows.append(dict(source=AID,tran=r['transit_id'],obs=b['obs_time_rv'],drift_secs=diff,npix=n[j],CCD=b['combined_ccds'],deblend=b['deblended_ccds'],
            SNR=sn[j],error=s[j],valid_rv=r['rv_validity_flag'],reason=r['rv_invalid_reason'],keep=int(u[j]),extra=int(g[j])))
    save(OUT/'epochs.csv',rows)
    return t,y,e,m,n,s,sn,g,u
def loglike(b,a,m=1.,width=.55):
    # Normalized, positive Gaussian prior on a line-depth scale shared by
    # epochs. The normalization refers to the no-line continuum fit.
    q=b+m/width**2;v=a+1./width**2
    return .5*q*q/v-.5*m*m/width**2-.5*np.log(v*width**2)+log_ndtr(q/np.sqrt(v))-log_ndtr(m/width)
def profiles(x,star):
    t,y,e,m,n,s,sn,g,u=x
    # Estimate adjacent-pixel correlations and per-spectrum scatter without
    # using a velocity or any time ordering. These are nuisance diagnostics.
    p=np.polynomial.legendre.legvander((WL-858.)/12.,4)
    noise=[];lag=[]
    for z,I,h in zip(y,m,s):
        w=z[I];q=p[I]
        r=w-q@np.linalg.lstsq(q,w,rcond=None)[0]
        f=np.clip(r,-4.*h,4.*h)
        noise.append(np.sqrt(np.mean(f*f)))
        lag.append([f[k:]@f[:-k]/(f@f)for k in (1,2,3)])
    lag=np.asarray(lag)
    rho=np.median(lag[u,0]);assert abs(rho)<.7,rho
    scores={}
    for label,cor in [('main',rho),('ind',0.),('high',min(.58,rho+.13))]:
        b=[];a=[];sen=[]
        for k,(I,h) in enumerate(zip(m,s)):
            w=max(h,noise[k])*(1.18 if label=='high'else 1.)
            # Avoid signal-dependent Poisson weights at these low counts.
            # Common AR(1) approximation, restarting at each detector gap.
            rr=np.r_[0.,cor*(np.diff(np.where(I)[0])==1)]
            def residual(z):
                x=z[:,I]
                return ((x-np.roll(x,1,axis=1)*rr)/np.sqrt(1.-rr**2)/w)
            H=residual(p.T).T
            M=residual(np.vstack((y[k],star))).T
            Q,_=np.linalg.qr(H)
            D=M-Q@(Q.T@M)
            U=D[:,1:]
            b.append(D[:,0]@U);a.append((U*U).sum(0))
            # Diagonal Fisher scale near the coarse systemic velocity.
            i=np.argmin(abs(V+30.))
            sen.append(1./np.linalg.norm((U[:,i+1]-U[:,i-1])/(V[i+1]-V[i-1])))
        scores[label]=(np.asarray(b),np.asarray(a),np.asarray(sen))
    return scores,dict(rho=rho,rho2=np.median(lag[u,1]),rho3=np.median(lag[u,2]),inflation=np.median(np.asarray(noise)[u]/s[u]))
def main():
    OUT.mkdir(exist_ok=True)
    info=[];x=data(info);rows=[];record=[]
    for name in ('gl752','gj406','vb10'):
        ref=template(name,info)
        d,aux=profiles(x,ref)
        for mode,(b,a,e)in d.items():
            for spec,z in [('clean',x[-1]),('all',x[-2])]:
                L=loglike(b[z].sum(0),a[z].sum(0))
                use=(V>=-115.)&(V<=55.)
                v,L0=V[use],L[use];w=np.exp(L0-logsumexp(L0))
                mid=v[L0.argmax()]
                q=np.interp([.05,.50,.95],w.cumsum()-.5*w,v)
                r=dict(template=name,weight=mode,pixels=spec,n=int(z.sum()),snr=np.median(x[6][z]),medsigma=np.median(e[z]),fisher=np.sum(e[z]**-2)**-.5,
                     peak=mid,Lmax=max(L0),Lave=logsumexp(L0)-np.log(len(v)),v05=q[0],v50=q[1],v95=q[2],**aux)
                rows.append(r)
                if spec=='clean' and mode=='main':print(name,r,flush=True)
                for k in np.where(z)[0]:
                    record.append(dict(template=name,weight=mode,pixels=spec,tran=x[0]['transit_id'][k],error=e[k]))
                path=OUT/f'{name}_{mode}_{spec}.npz'
                np.savez_compressed(path,v=V,b=b[z],a=a[z],time=x[0]['obs_time_rv'][z],id=x[0]['transit_id'][z])
    save(OUT/'sources.csv',info)
    save(OUT/'summary.csv',rows);save(OUT/'sensitivity.csv',record)
if __name__=='__main__':main()
