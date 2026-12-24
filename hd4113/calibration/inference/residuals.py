"""Posterior predictive residual checks. Report both within- and between-transit lack of fit."""
import sys,json
import numpy as np
from scipy.stats import chi2, norm
from scipy.special import ndtr
from predictions import make,read,take,table,stats,q,OUTPUT,FITS
from predictive import compute
from epoch import CCD
from setup_fit import fitted
def calculate(case='joint',stride=6):
    d=take(read(case),slice(None,None,stride))
    m=fitted(case)
    assert m.shared and m.meta['hip'] and len(m.meta['labels'])==6
    typ=m.rows[:,1];rv=typ==0;g=typ==1;h=typ==2;im=typ==3
    err=m.rows[g,3];group=m.rows[g,4].astype(int)
    delta=[];track=[];zs=[];allcheck={};maxz=[];over=[]
    icov=np.linalg.inv(m.image_covariance)
    for lo in range(0,len(d['star']),150):
        dd=take(d,slice(lo,lo+150))
        check,r=compute(m.rows,m.meta,dd)
        delta.append(r)
        check.pop('SPHERE')
        N=len(r)
        var=.001**2*dd.get('J_CCD',np.zeros(N))[:,None]**2+err**2
        tr=.001**2*dd['J_Gaia'][:,None]**2
        cz=[];zbar=[];means=[];within=0.
        for u in np.unique(group):
            ix=group==u
            x=r[:,g][:,ix]
            s=var[:,ix]
            w=1/s
            vs=1/w.sum(1,keepdims=True)
            avg=(w*x).sum(1,keepdims=True)*vs
            within+=((x-avg)**2*w).sum(1)
            means.append(avg)
            zbar.append(avg/np.sqrt(vs+tr))
            if ix.sum()>1:cz.append((x-avg)/np.sqrt(s-vs))
        track.append(np.hstack(means));zs.append(np.hstack(zbar))
        standardized=np.hstack(cz)
        maxz.extend(np.max(abs(standardized),axis=1))
        over.extend(np.sum(abs(standardized)>3,axis=1))
        check['Gaia within']=within
        check['Gaia means']=(zs[-1]**2).sum(1)
        np.testing.assert_allclose(check['Gaia'],within+check['Gaia means'],atol=1.e-7)
        check['Gaia']=within+check['Gaia means']
        check['images']=np.einsum('ij,jk,ik->i',r[:,im],icov,r[:,im])
        check['H2']=np.einsum('ij,jk,ik->i',r[:,im][:,:8],icov[:8,:8],r[:,im][:,:8])
        check['GRAVITY']=check['images']-check['H2']
        check['velocities']=sum(check[inst] for inst in m.meta['n_rv'])
        for key,val in check.items():allcheck.setdefault(key,[]).extend(val)
    res=np.vstack(delta);means=np.vstack(track)
    n=m.meta['n_groups']
    counts={**m.meta['n_rv'],'velocities':int(rv.sum()),'Hipparcos':int(h.sum()),'Gaia within':int(g.sum()-n),
            'Gaia means':n,'Gaia':int(g.sum()),'images':int(im.sum()),'H2':8,'GRAVITY':4}
    result={}
    for name,x in allcheck.items():
        ne=counts[name];result[name]=dict(n=ne,chi=q(x),tail=float(np.mean(chi2.sf(x,ne))))
        print(name,ne,'%.2f %.5g'%(np.median(x),result[name]['tail']),flush=True)
    result['outliers']=dict(max_abs_z=q(maxz),n_gt_3=q(over),upper_bound_max_tail=np.mean(np.minimum(1.,2*len(err)*ndtr(-np.asarray(maxz)))))
    result['rms_at_median']={k:float(np.mean(np.median(x,axis=0)**2)**.5) for k,x in [('ccd_mas',res[:,g]),('transit_mas',means),('hip_mas',res[:,h]),('rv_mps',res[:,rv])]}
    c=CCD()
    zmean=np.median(np.vstack(zs),axis=0)
    p=means.mean(0)
    tbl=[]
    for j,u in enumerate(np.unique(group)):
        mask=(c.group==u)&c.good
        tbl.append(dict(transit=int(u),period=int(np.unique(c.period[mask])[0]),transit_id=int(c.transits[u]),gate=int(np.median(c.gate[mask])),
            n=int((group==u).sum()),jd=float(np.mean(c.jd[mask])),mean_residual_uas=float(p[j]*1000),
            z=float(zmean[j]),scan_pa=float(np.mean(np.rad2deg(c.u[mask])))))
    table(OUTPUT/(case+'_transits.csv'),tbl)
    result['worst_transit']=tbl[np.argmax(abs(zmean))]
    val=np.quantile(res,[.16,.50,.84],axis=0).T
    np.savez_compressed(OUTPUT/(case+'_residuals.npz'),residual=val,kind=typ,group=m.rows[:,4],jd=m.rows[:,0])
    (OUTPUT/(case+'_residuals.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result['outliers'],result['rms_at_median'])
if __name__=='__main__':
    for name in sys.argv[1:] or ['joint']:calculate(name)
