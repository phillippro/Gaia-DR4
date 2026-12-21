"""Run from the G3425_joint_fit.zip extraction, with directory of matches.csv as argument."""
import numpy as np
import pandas as pd
import sys
from pathlib import Path
from scipy.special import logsumexp
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
wd=Path(sys.argv[1]); stars=pd.read_csv(wd/'matches.csv',dtype={'source_id':str})
Z=np.linspace(-.4,.4,1601)
def calibration(sample,scale,random,extra):
    """Log-normal common distance scale and robust two-component residual likelihood."""
    t=np.linspace(-5,5,161)
    loglike=-.5*t[:,None]**2+np.zeros((len(t),len(Z)))
    for r in sample.itertuples():
        true=r.external_plx*np.exp(-scale*t[:,None])
        # Shift the published magnitude/colour correction differentially, leaving its absolute zero free.
        residual=r.parallax-true - (r.tentative_parallax_bias-(-.065734))-Z
        sigma=np.hypot(r.parallax_error,random*true)
        wide=np.hypot(sigma,.30)
        loglike+=np.logaddexp(np.log(.95/sigma)-.5*(residual/sigma)**2,
                               np.log(.05/wide)-.5*(residual/wide)**2)
    lp=logsumexp(loglike,axis=0)
    p=np.exp(lp-lp.max())
    if extra:p=gaussian_filter1d(p,extra/(Z[1]-Z[0]),mode='constant',truncate=8)
    dev=-2*np.log(np.maximum(p/p.max(),1e-280))
    cdf=np.cumsum(p)/p.sum()
    return PchipInterpolator(Z,dev),np.interp([.16,.50,.84],cdf,Z),Z[np.argmax(p)]
code=Path('analysis.py').read_text().split("if __name__=='__main__'")[0]
code=code.replace('if light:p0+=','p0+=[zp];lo+=[-.35];hi+=[.35]\n if light:p0+=')
code=code.replace('(pi+zp)*pf','(pi+p[21])*pf').replace('if detail:return','parts.append(np.array([np.sqrt(max(0,caldev(p[21]))+1e-9)]))\n  if detail:return')
ctx={};exec(code,ctx)
ctx['dy']=np.hypot(ctx['dy'],.0153736981859641)
out=[]
for radius,scale,rand,extra in [(3,.03,.075,0),(1,.03,.075,0),(2,.03,.075,0),(3,.05,.075,0),(3,.03,.10,0),(3,.03,.075,.02),(3,.05,.10,.03),(5,.03,.075,0)]:
    if radius==5 and stars.sep_deg.max()<3:continue
    sub=stars.loc[stars.sep_deg<radius]
    dev,qs,mode=calibration(sub,scale,rand,extra);ctx['caldev']=dev
    def best(light):
        fs=[ctx['run'](x,light,False,1) for x in [mode,.045]]
        return min(fs,key=lambda f:f.cost)
    b=best(True);d=best(False)
    n=len(ctx['y'])+len(ctx['vr'])+9
    out.append(dict(radius_deg=radius,n_ref=len(sub),scale=scale,rand=rand,extra=extra,z16=qs[0],z50=qs[1],z84=qs[2],delta_bic=2*(d.cost-b.cost)-np.log(n),bright_pi=b.x[7],dark_pi=d.x[7],flux_ratio=b.x[-1],bright_z=b.x[21],dark_z=d.x[21]))
pd.DataFrame(out).to_csv(wd/'results.csv',index=False)
