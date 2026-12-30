"""Additional orientation proposals for resolved stellar binaries.
Only the proposals use the published single-lined or astrometric fits.
The normalization in align.py uses original epoch data throughout.
"""
from align import *
from rvhosts import load_nss,EPOCH
def axis_factor(frame):
    return next((float(s[3:])/1000. for s in frame.split('_')if s.startswith('eta')),1.)
def swapped(h,S,fixed,orig,nodes,jw):
    # Put mass at the typical A and B jitter scales for the control
    # and its reference, with 10% spread over their entire support.
    steps=orig.shape[1]
    x=(np.arange(steps)+.5)/steps
    sig=.006*np.exp(9.*x)
    p=np.zeros((2,steps))
    for k in range(2):
        v=jw.sum(1-k)
        a=v@nodes
        p[k]=np.exp(-.5*((x-a)/max(.017,np.sqrt(v@(nodes-a)**2)))**2)
        p[k]/=p[k].sum()
    b=.006*np.exp(9.*np.array([jw.sum(1)@nodes,jw.sum(0)@nodes]))
    values=[]
    for A in S:
        z=np.zeros((2*steps,23));z[:,:2]=b;z[:,9:16]=A
        z[steps:,1]=sig
        L=solve(h,z[steps:],2)[:,0]
        z[:steps,0]=sig;z[:steps,1]=sig[np.argmax(L)]
        second=solve(h,z[:steps],2)[:,0]
        values.append(np.stack([vf.norm(second),vf.norm(L)]))
    return .10/steps+.22*p+.68*np.mean(values,axis=0)
class Bright(Align):
    def __init__(self,*args):
        super().__init__(*args)
        # The full support is retained irrespective of the jitter scales
        # used to locate the mode.
        self.fixed=np.array(dict(w03=(.012,.15),w14=(.012,.07),w02=(.165,6.9),w16=(.05,1.30),w13=(.083,.077),w07=(.02,.07),w05=(.016,.046)).get(self.key,(.05,.10)))
        if self.key=='w07':
            # Constant axes remove the strong local correlation between
            # the slope parameters in the velocities-only approximation.
            self.L=np.diag([4.,1.,.7,.7,.75])
            self.ld=np.log(np.diag(self.L)).sum()
    def sky_initial(self):
        key=self.key
        if key in ('w02','w14'):return []
        k=load_nss(key)
        theta=float(k['arg_periastron'])
        p=float(k['period'])*(1.-vf.LB)
        t=vf.tdb(EPOCH+float(k['t_periastron']))
        om=np.radians(theta)
        if key=='w07':om-=np.pi
        x1=np.array([p,float(k['eccentricity']),t,om,float(k['semi_amplitude_primary']or 2.22)*1000.])
        forms=[x1,self.best]
        c=-np.cos(np.radians(float(k['inclination']or '105.')))
        n=np.radians(90.-float(k['pos_ascending_node']or '0.'))
        if key=='w03':
            x1[-1]=self.g.k
            y=x1.copy();y[3]+=np.pi
            return [np.r_[self.g.coords(v)-self.z0,c,n+j*np.pi] for j,v in enumerate((x1,y))]
        if key=='w07':
            n+=np.pi
            forms.extend([np.array([1862.529,.632,2456932.45,np.radians(-62.51),2211.55]),
                          np.array([1869.25,.6298,2458795.4,np.radians(-62.35),2279.])])
        points=[]
        for x in forms:
            a=np.linalg.solve(self.L,self.g.coords(x)-self.z0)
            if not np.isfinite(self.g.logp(self.g.coords(x)[None,:])[0]):continue
            if key=='w16':
                v=np.zeros((120,7));v[:,:5]=a
                v[:,5:]=np.array(np.meshgrid(np.linspace(-.65,.65,5),T*np.arange(24)/24.)).reshape(2,-1).T
                points.append(v[self.evaluate(v).argmax()])
            else:points.append(np.r_[a,c,n])
        return points
    def refine(self,x):
        # A small number of safeguarded, curvature-scaled Newton steps
        # finish L-BFGS in very anisotropic posteriors.
        now=self.evaluate(x[None,:])[0]
        for i in range(16):
            C,e=self.hessian(x)
            D=C.T*.0001
            v=self.evaluate(np.vstack((x+D,x-D)))
            g=(v[:7]-v[7:])/.0002
            if np.linalg.norm(g)<.0005:break
            d=C@g
            probes=x+d*np.exp2(-np.arange(15.))[:,None]
            l=self.evaluate(probes);j=np.argmax(l)
            if l[j]<now+1.e-8:break
            x=probes[j];now=l[j]
        return x
    def modes(self):
        initial,scores=super().modes()
        start=[*initial]+[self.fit(p)for p in self.sky_initial()]
        best=[];selected=[]
        for a in start:
            p=self.refine(a)
            p[-1]=self.ref+rl.wrap(p[-1]-self.ref)
            if any(np.linalg.norm(q-p)<.025 for q in selected):continue
            selected.append(p)
        # If the estimated Gaia scatter differs from that of the initial
        # proposal, update the center and repeat. The integration below
        # restores each original jitter prior independently.
        pts=np.array(selected);j=np.argmax(self.evaluate(pts));base=pts[j]
        for _ in range(2):
            x=self.unpack(base[None,:]);u=stellar(x,*base[None,5:].T)[0];u[3]*=self.factor
            p=pilotgrid(self.h,u,self.fixed,128)
            j=np.argmax(p,axis=1)
            val=.006*np.exp(9.*(j+.5)/128.)
            val=np.maximum(val,.011)
            if np.max(abs(np.log(val/self.fixed)))<.25:break
            self.fixed=val
            base=self.refine(self.fit(base))
            selected.append(base)
        last=[]
        for a in selected:
            p=self.refine(a)
            p[-1]=self.ref+rl.wrap(p[-1]-self.ref)
            if any(np.linalg.norm(q-p)<.025 for q in last):continue
            last.append(p)
        a=np.array(last);l=self.evaluate(a);idx=np.argsort(-l)
        a=a[idx];l=l[idx];ok=l>l[0]-12.
        print('modes',self.key,self.factor,self.fixed,l,self.unpack(a[ok]),flush=True)
        return a[ok],l[ok]


def star_only(h,z):
    """Verify A-only factorization by discarding every B row."""
    def direct(mask):
        h.model=mask
        h.u[14:28]=z[2:16]
        D,y,C=h.design(np.log(z[:2]/.006)/9.)
        ii=np.flatnonzero(h.data[:,7]==0)
        G=D[ii,h.extra:]
        assert np.max(abs(D[ii,:h.extra]))<1.e-10
        c=C[np.ix_(ii,ii)]+h.meta[5]**2*(G[:,11:13]@G[:,11:13].T)
        m=G[:,[0,1,2,3,4,6]]
        A=solve_triangular(np.linalg.cholesky(c),np.c_[m,y[ii]],lower=True)
        q,r=np.linalg.qr(A[:,:-1])
        v=A[:,-1]-q@(q.T@A[:,-1])
        return -.5*v@v-np.log(abs(r.diagonal())).sum()
    full=solve(h,z[None,:],1)[0,0]-solve(h,z[None,:],0)[0,0]
    return abs(full-(direct(1)-direct(0)))

