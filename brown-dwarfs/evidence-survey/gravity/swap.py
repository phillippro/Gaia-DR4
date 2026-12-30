"""Calibrate the CD−35 2722 visits with raw normal and reversed HD 30003 scans.
Phase convention and squared imaginary part of the complex square root follow
ExoGRAVITY swap_reduce.py and create_phase_reference.py. Scan both sky
coordinates independently of the subsequent fit to CD−35. The acquisition
offset of the fibres only sets the search box. All distances in mas.
"""
from astrometric import *
from scipy.optimize import least_squares
NIGHTS=['59859','60221']
def ids(yr,kind):
    i=12*int(yr)
    return [i+k for k in ([0,1,2,3,6,7,8,9] if kind=='cal' else [4,5,10,11])]
def observations(ix,met='flux',flags=19,arc=5.,ft=.2,normalize=True):
    cut=ft*np.mean([np.mean(abs(archive('cd',i)['VISDATA_FT'])) for i in ix])
    p=[getdata('cd',i,met,flags,arc,cut,normalize) for i in ix]
    assert all(np.all(a['w']==p[0]['w']) and np.array_equal(a['st'][:6],p[0]['st'][:6]) for a in p)
    return p
class Swap:
    def __init__(self,p):
        self.obs=p
        self.sign=np.array([np.sign(a['pos'][0]) for a in p])
        assert np.all(np.abs(self.sign)==1) and len(np.unique(self.sign))==2
        self.center=np.mean([a['pos']*s for a,s in zip(p,self.sign)],0)
        self.w=p[0]['w'];n=len(self.w)
        self.vel=2.2e-6/self.w
        data=[];amp=[];q=[];ct=[]
        for a,s in zip(p,self.sign):
            z=np.where(a['valid'],a['z'],0.)
            uv=s*np.c_[a['u'],a['v']]*TAU*MAS/2.2e-6
            order=z.reshape(-1,6,n)
            ns=a['valid'].reshape(order.shape).sum(0)
            amp.append(np.sum(abs(order),0)/np.maximum(ns,1))
            data.append((z*np.exp(1j*(uv@self.center)[:,None]*self.vel)).reshape(order.shape))
            q.append(uv.reshape(-1,6,2));ct.append(ns)
        self.amps=np.array(amp)
        self.swapped=self.sign<0.
        self.amp=np.mean(self.amps[self.swapped],axis=0)
        self.total=np.array(ct);self.uv=np.array(q);self.data=np.array(data)
        self.n=np.array([self.total[g].sum(0) for g in [~self.swapped,self.swapped]])
        self.good=np.min(self.n,axis=0)>0
        assert np.all(self.good.sum(1)>50)
        self.norm=np.sum(self.amp[self.good]**2)
    def aligned(self,xy):
        opd=self.uv@(np.asarray(xy)-self.center)
        return (self.data*np.exp(1j*opd[:,:,:,None]*self.vel)).sum(1)
    def mean(self,xy):
        z=self.aligned(xy)
        a,b=np.array([z[g].sum(0) for g in [~self.swapped,self.swapped]])/np.maximum(self.n,1)
        return a,b
    def exact(self,xy,result=False):
        a,b=self.mean(xy)
        z=a*np.conj(b)
        score=.5*(abs(z)-z.real)
        score[~self.good]=0.
        if result:
            return np.sum(score)/self.norm,np.sum(z.real)/np.abs(z).sum()
        return np.sum(score)/self.norm
    def reference(self,xy,weights=None,amplitude='swap'):
        z=self.aligned(xy)
        w=np.ones(len(z)) if weights is None else np.array(weights)
        y=(z/np.maximum(self.total,1))*w[:,None,None]
        den=np.sum((self.total>0)*w[:,None,None],axis=0)
        phase=np.angle(y.sum(0))
        if amplitude=='swap':
            k=self.swapped
        elif amplitude=='both':k=np.ones(len(z),bool)
        elif amplitude=='normal':k=~self.swapped
        else:raise ValueError(amplitude)
        a=np.average(self.amps[k],weights=w[k],axis=0)
        phase[(den==0)|~self.good]=np.nan
        return phase,a
    def map(self,radius=40.,step=.30):
        # Demodulate at the acquisition coordinate first to preserve the delay
        # from Earth rotation. Only the coarse search approximates the small
        # change of delay within an exposure by its mean. All peaks are then
        # refined at every actual baseline, DIT and wavelength.
        axis=np.linspace(-radius,radius,2*int(np.ceil(radius/step))+1)
        Y=np.stack(np.meshgrid(axis,axis),axis=-1).reshape(-1,2)
        q=np.zeros(len(Y))
        m=self.data.sum(1)
        d=self.uv.mean(axis=1)
        for a in np.where(~self.swapped)[0]:
            for b in np.where(self.swapped)[0]:
                z=m[a]*np.conj(m[b])/np.maximum(1,self.n[0]*self.n[1])
                for uv,y in zip(d[a]-d[b],z):
                    t=Y@uv
                    knots=np.arange(t.min()-1.,t.max()+1.01,.40)
                    f=CubicSpline(knots,np.exp(1j*knots[:,None]*(self.vel-1.))@y)
                    q+=(np.exp(1j*t)*f(t)).real
        q=q.reshape(len(axis),-1)
        top=np.nonzero((q==maximum_filter(q,size=5,mode='nearest')).ravel())[0]
        order=top[np.argsort(-q.ravel()[top])]
        return Y[order]+self.center,q.ravel()[order]/self.norm
    def solve(self,ntop=6):
        pts,scores=self.map()
        rows=[]
        for rank,(p,q) in enumerate(zip(pts[:ntop],scores[:ntop])):
            fit=minimize(self.exact,p,bounds=list(zip(p-.55,p+.55)),method='L-BFGS-B',
                         options=dict(ftol=1.e-14,gtol=3.e-8))
            ll,r=self.exact(fit.x,True)
            rows.append(dict(coarse=rank,grid=q,east=fit.x[0],north=fit.x[1],loss=ll,cos_phase=r,
                             far=max(abs(fit.x-p))>.54))
        rows.sort(key=lambda a:a['loss'])
        return rows
def solve(yr,variant='standard',ntop=6,**kwargs):
    obs=observations(ids(yr,'cal'),**kwargs)
    table=[]
    for group,p in [('whole',obs),('early',obs[:4]),('late',obs[4:])]:
        sw=Swap(p);a=sw.solve(ntop)
        for rank,row in enumerate(a):
            table.append(dict(night=NIGHTS[yr],variant=variant,group=group,rank=rank,ref_e=sw.center[0],
                          ref_n=sw.center[1],valid=int(sw.good.sum()),**row))
        print(group,*[round(a[0][k],5) for k in ('east','north','loss','cos_phase')],round(a[1]['loss'],4),flush=True)
    save('cal_'+NIGHTS[yr]+'_'+variant,table)
    return table
if __name__=='__main__':
    yr=int(sys.argv[1])
    v=int(sys.argv[2]) if len(sys.argv)>2 else 0
    label,args=variants()[v]
    solve(yr,label,**args)

