"""Low-rank nuisance terms, Hipparcos and ground RV extensions for paired absolute tracks.

Named -nss runs condition on the Gaia catalogue P, e and epoch only. Fit four
new coefficients with independent, zero-mean priors, not the published fit.
They are sensitivity analyses only, never evidence for an orbit found with
those epochs. -angle places a separate K3,K5 model on each component.
"""
from likelihood import *
from likelihood import Likelihood as Basic
from check import orbit
import search
def ground(key,tags,labels):
    rows=[o for o in read(D/'ground.csv') if o['key']==key]
    keep=['LICK6','LICK8','003','004'] if key=='hd89744' else ['KECKpre','KECKpost']
    if 'older' in tags:keep=['001','LICK8','002','004']
    if 'nasa' in tags:keep=['001','003','004']
    if 'lick' in tags:keep=['LICK6','LICK8']
    if 'het' in tags:keep=['003','004']
    if 'afoe' in tags:
        assert key=='hd89744'
        # Plotted AFOE velocities only. Observatory an additional RV group.
        raw=read(D/'afoe.csv')
        assert len(raw)==74 and all(x['instrument']=='AFOE00' for x in raw)
        if 'cut1' in tags:
            raw=[x for x in raw if x['omit_one']=='0']
            assert len(raw)==73
        keep.append('AFOE00')
        rows.extend(raw)
    cat=GA[SYSTEMS[key]['a_id']]
    # m/s/yr. Correct secular acceleration in the wide system.
    acc=2.298e-5*(float(cat['pmra'])**2+float(cat['pmdec'])**2)/float(cat['parallax'])
    data=[]
    for inst in keep:
        v=np.array([qrow(o,'jd','rv_ms','sigma_ms') for o in rows if o['instrument']==inst])
        assert len(v)>3
        v=v[np.argsort(v[:,0])]
        # Average same-night integrations if present, then add the
        # instrument's independent astrophysical/error jitter once per night.
        z=np.floor(v[:,0])
        for n in np.unique(z):
            a=v[z==n];w=a[:,2]**-2
            t,y=np.average(a[:,:2],weights=w,axis=0);t-=JD
            data.append([t,(y-t/Y*acc)*.001,.001/np.sqrt(w.sum()),len(labels)])
        labels.append(inst)
    return data
def hip_rows(k,tags):
    alt='java' in tags and k in ('hd89744','hd221356')
    path=D/'hip.csv' if not alt else P.parent/'extended'/'input'/'hip_control.csv'
    version='dvd' if 'dvd' in tags else 'java'
    rows=[v for v in read(path) if v['key']==k and v.get('version',version)==version]
    assert rows,k
    if 'accepted' in rows[0]:
        if 'withBad' not in tags:rows=[v for v in rows if v['accepted']=='1']
        assert len(rows)>=60
    else:assert len(rows) in (93,72)
    return rows
class Extended(Basic):
    def __init__(self,which,model=0):
        super().__init__(which,model)
        k=self.key;labels=self.src;tags=self.tags
        self.engine.ps_free(self.ptr);self.ptr=None
        self.xy=[];self.nhip=0;self.nGaia=self.ng;self.nrv0=len(self.rv)
        if 'hip' in tags:
            assert not self.close or k=='g239'
            head=[];F=[]
            g=GA[SYSTEMS[k]['a_id']];rv=float(g['radial_velocity'] or 0);pi=float(g['parallax'])
            for r in hip_rows(k,tags):
                t,u,v,y,s,pf,h=qrow(r,'t','u','v','global_y' if 'global' in tags else 'y','s','pf','year')
                head.append([t,u,v,y,np.hypot(.60,s),pf,0.,0.,1.-rv*t/KV*(pi/1000.)/206264.806247,0.,0.])
                F.append([u,v,.22*u*h,.22*v*h])
            self.nhip=len(head)
            self.data=np.vstack([self.data[:self.ng],head,self.data[self.ng:]])
            self.ng+=self.nhip
            R=np.zeros((len(self.data),4))
            R[self.nGaia:self.ng]=np.array(F)*(2 if 'wideFrame' in tags else 1)
            self.xy.append(('frame',R))
        if 'ground' in tags:
            assert (not self.close or k=='g239') and 'noRV' not in tags
            nr=len(labels)
            self.rv=np.vstack([self.rv,ground(k,tags,labels)])
            self.dim+=len(labels)-nr
        t,u,v,_,_,_,_,B,d,_,_=self.data.T;obs=np.arange(len(t));im=obs>=self.ng;ga=obs<self.nGaia
        if 'deltaPi' in tags:
            # Independent B parallax-like offset for catalogue zero point
            # or chromatic residuals. Keep angular orbit conversion tied to
            # actual common distance. Pad to a 4-column factor. Unused
            # coefficients have a unit, normalized Gaussian prior.
            assert not self.close and not self.ni
            F=np.zeros((len(t),4))
            F[:,0]=self.data[:,5]*d*(B==1)*ga*(2. if 'free' in tags else .20)
            self.xy.append(('pf',F))
        if 'angle' in tags:
            theta=np.arctan2(u,v)
            w=.35 if 'narrow' in tags else (4. if 'relax' in tags else 1.5)
            H=w*np.c_[np.sin(3*theta),np.cos(3*theta),np.sin(5*theta),np.cos(5*theta)]
            for i in (0,1):self.xy.append(('k'+'AB'[i],H*(ga&(B==i))[:,None]))
        if 'nss' in tags:
            r,=[x for x in read(D/'nss.csv') if x['key']==k]
            p,e,f=qrow(r,'period','eccentricity','t_periastron')
            X,_=orbit(t,p,e,-f/p)
            h=int(r['body']=='B')
            b=np.where(im,2*h-1,B==h)*d
            if 'clockFree' in tags:b[self.nGaia:self.ng]=0.
            F=3.*np.c_[u*X[:,0],u*X[:,1],v*X[:,0],v*X[:,1]]*b[:,None]
            self.xy.append(('ephem',F))
        self.cols=np.ascontiguousarray(np.column_stack([a[1] for a in self.xy]) if self.xy else np.zeros((len(t),0)))
        self.extra=self.cols.shape[1]
        assert self.extra<=(16 if self.K==15 else 12)
        self.dim+=self.extra*self.law
        self.data=np.ascontiguousarray(self.data)
        self.rv=np.ascontiguousarray(self.rv)
        self.engine.ps_attach.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p]
        self.engine.ps_attach.restype=None
        self.ptr=self.engine.ps_create(self.ng,self.ni,len(self.rv),self.K,self.law,
                self.data.ctypes.data,self.rv.ctypes.data,self.meta.ctypes.data)
        self.engine.ps_attach(self.ptr,self.extra,self.nhip,self.cols.ctypes.data)
        self.u=np.pad(self.u,(0,self.extra));self.o=np.pad(self.o,(0,self.extra))
        self.up=self.u.ctypes.data;self.op=self.o.ctypes.data
        # Instrument velocity jitters use a different prior than the Gaia RVS series.
        self.jrv0=4*int(self.close)+2
        self.termi=self.jrv0+len(labels)
        self.iSig=self.dim-7*len(self.planets)
        if self.extra and self.law:assert self.iSig==self.termi+self.K+self.extra
        assert len(labels)<=9
        self.Aband=(10.,300.);self.fmax=.10
        if 'yearA' in tags:
            self.Aband=(300.,900.);self.fmax=.35;assert k=='2m0219'
        if 'longA' in tags:
            self.Aband=(10.,1300.);self.fmax=.35;assert k=='2m0219'
        if 'known' in tags:
            self.Aband=(250.,264.);assert k=='hd89744'
    def vector(self,z):
        zz=z
        if self.law and self.extra:
            l=self.iSig-self.extra
            self.u[60:]=ndtri(z[l:self.iSig])
            zz=np.r_[z[:l],z[self.iSig:]]
        p=super().vector(zz)
        for i,inst in enumerate(self.src):
            if inst!='Gaia':p[49+i]=.0004*math.exp(math.log(1./.0004)*z[self.jrv0+i])
        if (self.model&1) and self.Aband!=(10.,300.):
            assert not self.close
            j=self.iSig;lo,hi=self.Aband
            p[14]=lo*(hi/lo)**z[j]
            p[17]=.001*(self.meta[2]*(p[14]/Y)**2)**(1./3)*(self.fmax/.001)**z[j+3]
        return p
    def summarize(self,x,p,m,w,q):
        x.update(n_A=x['n_A']-self.nhip,extra=self.extra,nhip=self.nhip,nrvs=self.nrv0,
                 nground=len(self.rv)-self.nrv0,Plo=self.Aband[0],Phi=self.Aband[1])
        for j,k in enumerate(self.src):
            for s,u in zip(['05','16','50','84','95'],q(p[:,49+j]*1000,w)):x['sigma_'+k+s]=u
            x['N_'+k]=sum(self.rv[:,3]==j)
        if self.model&1:
            x['A_540']=w@((p[:,14]>520)&(p[:,14]<560))
            for s,u in zip(['05','16','50','84','95'],q(np.rad2deg(np.arccos(p[:,18])),w)):x['incA'+s]=u
        # Conditional means of the nuisance coefficients when sampled
        # linear parameters are fixed. Do not use as posterior intervals.
        for j,(label,_) in enumerate(self.xy):
            a=m[:,62+4*j:66+4*j]
            x['coef_'+label]=np.linalg.norm(w@a)
            if label=='ephem':x['alpha_nss_at_mean']=np.linalg.svd((3.*(w@a)).reshape(2,2),compute_uv=False)[0]
if __name__=='__main__':
    search.Likelihood=Extended;search.main()

