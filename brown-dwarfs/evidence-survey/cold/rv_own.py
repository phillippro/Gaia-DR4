"""Relative velocities using each star's own barycentric epoch spectra.

Do not use the published velocity to centre, align, or select a visit.
Leave a visit out of its comparison spectrum, project continuum and
marginalize line contrast. Rebuild the template for each injection.
"""
from rvs_pixel import *
from scipy.special import logsumexp
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d,binary_erosion
H=F/'reference'
class Data:
    def __init__(self,key):
        self.key=key
        self.R,self.y,self.e,self.m=data(key,'clean')
        self.s,self.rho=noise('main',prep(self.y,self.e,self.m))
        self.n=len(self.y)
        self.ks=np.flatnonzero(self.m.all(0))
        self.safe=binary_erosion(self.m.all(0),iterations=4)
        assert self.safe.sum()>780
        self.w=W[self.ks]
        self.velocity=np.arange(-12.,12.001,.15)
    def solve(self,kind,add=0.,rounds=3):
        w=self.w
        y=self.y[:,self.ks].copy()
        dx=add*np.sin(np.arange(len(y))*2.077+.4)
        q=np.linspace(-1.,1.,len(w))
        weight=(1./self.s**2)[:,None]
        center=lambda v:v-np.average(v,weights=weight[:,0])
        if add:
            # Shift the entire pixel vector, including any correlated
            # residuals, before coadding; this is a scale check only.
            y=np.stack([CubicSpline(w,b)(w/(1.+a/C))for a,b in zip(dx,y)])
        vel=self.velocity
        v=np.zeros(self.n);initial=None
        for epoch in range(rounds+1):
            u=w[None,:]*(1.+v[:,None]/C)
            z=np.stack([CubicSpline(w,r)(x)for x,r in zip(u,y)])
            # Constant per-exposure noise avoids weighting individual
            # absorption lines by their measured flux.
            h=(weight*z).sum(0)
            templates=(h-weight*z)/(weight.sum()-weight)
            if kind=='smooth':templates=gaussian_filter1d(templates,.65,axis=1)
            offsets=[];unc=[];edge=[]
            for j,r in enumerate(y):
                full=np.ones_like(W);full[self.ks]=r
                grid=CubicSpline(w,templates[j])(W[None]/(1.+vel[:,None]/C))-1.
                b=0.;c=0.
                mask=kind if kind in ('metal','core')else 'all'
                for part in pieces(mask):
                    use=part&self.safe
                    extra=None
                    if kind=='width':
                        extra=gaussian_filter1d(grid[len(vel)//2],.8,order=2)[None]
                    _,op=design(full,use,self.s[j],self.rho,mask,extra)
                    f,g=op(grid);b=b+f;c=c+g
                log=margin(b,c)
                p=np.exp(log-logsumexp(log))
                m=p@vel
                offsets.append(m);unc.append(np.sqrt(p@(vel-m)**2));edge.append(p@(abs(vel)>10.5))
            v=center(np.array(offsets))
            if initial is None:initial=v.copy()
        return v,np.array(unc),initial,center(dx),np.array(edge)
    def run(self):
        out=[]
        for label in ['all','smooth','core','metal','width']:
            v,s,old,q,t=self.solve(label)
            a,b,h,x,g=self.solve(label,.75)
            c,d,r,y,f=self.solve(label,-.75)
            change=.5*(a-c)
            scale=(change@x)/(x@x)
            name='own_'+label
            print(self.key,name,self.n,self.rho,np.median(s),scale,np.std(change-x),max(t),flush=True)
            for j,row in enumerate(self.R):
                out.append(dict(key=self.key,method=name,tid=row['tid'],v=row['v'],error=row['err'],shift=v[j],sigma=s[j],
                    first=old[j],adjust=v[j]-old[j],edge=t[j],rho=self.rho,add=x[j],injected=change[j],scale=scale,
                    rms=np.std(change-x)))
        H.mkdir(exist_ok=True)
        save(H/f'own_{self.key}.csv',out)
if __name__=='__main__':Data(sys.argv[1].split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]).run()
