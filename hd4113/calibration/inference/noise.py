"""Separately diagnose within-transit scatter before choosing a noise model."""
from epoch import *
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
def audit():
    c=CCD()
    rows=c.rows()
    g=rows[:,4].astype(int); w0=rows[:,3]
    # Constant transit mean removed after subtracting a smooth sky solution.
    X=rows[:,5:11];t=(rows[:,0]-2457936.5)/365.25
    L=np.c_[X,(t*t)[:,None]*X[:,:2],(t**3)[:,None]*X[:,:2]]
    y=rows[:,2]
    z=y-L@np.linalg.lstsq(L/w0[:,None],y/w0,rcond=None)[0]
    by=np.eye(c.n)[g].T
    def assess(jitter=0.):
        v=w0**2+jitter**2
        normal=by@(1/v);mean=(by@(z/v))/normal
        r=z-mean[g]
        diff=r*r/v
        ratio=diff.sum()/(len(g)-c.n)
        ll=-.5*(diff.sum()+np.log(v).sum()+np.log(normal).sum())
        return dict(reml=ll,white_mas=jitter,chi2=diff.sum(),reduced=ratio,tail=chi2.sf(diff.sum(),len(g)-c.n),
        max_abs_z=np.max(np.abs(r)/np.sqrt(v-1/normal[g])),
        n_above3=int(np.sum(np.abs(r)/np.sqrt(v-1/normal[g])>3.)))
    opt=minimize_scalar(lambda j:-assess(j)['reml'],bounds=(0.,.3),method='bounded')
    result=dict(dof=len(z)-c.n,median_error=np.median(w0),formal=assess(),agis=assess(c.noise),estimate=assess(opt.x))
    (OUTPUT/'contrast.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
if __name__=='__main__':audit()
