"""Joint fit of the new Gaia tracks with Hipparcos intermediate data and
several independent stellar instruments. Keck reductions are alternatives.
"""
import analysis as a
from analysis import *
from scipy.special import ndtr
import itertools as it
ll.lib=lambda:fn('anchors.so')
O=HERE/'anchored';sr.S=O;sr.ROOT=HERE.parent/'outputs'/'anchored'
def ground(key,tags,labels):
    raw=[v for v in read(I/'optical.csv') if v['key']==key]
    g=ll.GA[ll.SYSTEMS[key]['a_id']]
    # Secular acceleration in m/s/yr. In the close binary case the
    # Kepler velocity is fitted separately by the compiled model.
    acc=2.298e-5*(float(g['pmra'])**2+float(g['pmdec'])**2)/float(g['parallax'])
    v=[]
    for site in ['K1','K2','AAT','S4','S5a','S5b']:
        rows=[r for r in raw if r['site']==site]
        if not rows:continue
        if site.startswith('K'):
            if 'noKeck' in tags:continue
            origin='CLS' if 'cls' in tags else 'HIRES'
            rows=[r for r in rows if r['origin']==origin]
            if 'shared' in tags:rows=[r for r in rows if r['common']=='1']
            if 'modern' in tags and site=='K1':continue
        if site.startswith('S'):
            if 'soph' not in tags:continue
            if 'trimS' in tags:rows=[r for r in rows if r['obs']!='1345530']
        if not rows:continue
        x,y='v','s'
        if 'localS' in tags and site.startswith('S'):x,y='local','local_err'
        if 'unshift' in tags and site.startswith('K'):x,y='uncorrected','uncerr'
        z=np.array([ll.qrow(r,'t',x,y) for r in rows])
        if site.startswith('S') and 'lateS' in tags:z[:,0]+=.5
        z=z[np.argsort(z[:,0])]
        assert np.min(z[:,2])>0.
        group=np.arange(len(z)) if 'unbin' in tags else np.floor(z[:,0])
        reference=np.median(z[:,1])
        for k in np.unique(group):
            p=z[group==k];w=p[:,2]**-2
            t,u=np.average(p[:,:2],weights=w,axis=0);t-=ll.JD
            v.append([t,(u-reference-t/Y*acc)*.001,.001/np.sqrt(w.sum()),len(labels)])
        labels.append(site)
    assert v and len(labels)<=8
    return v
ex.ground=ground
default_hip=ex.hip_rows
def hipframe(k,tags):
    if 'faint' not in tags:return default_hip(k,tags)
    assert k=='g239' and 'global' not in tags
    v='dvd' if 'dvd' in tags else 'java'
    rows=[r for r in read(I/'hip_faint.csv') if r['key']==k and r['version']==v and (r['accepted']=='1' or 'withBad' in tags)]
    assert len(rows)==len(default_hip(k,tags))
    return rows
ex.hip_rows=hipframe
class Anchored(Fit):
    def __init__(self,which,model=0):
        super().__init__(which,model)
        if 'ground' in self.tags and not self.close and 'flatRV' not in self.tags:
            assert self.meta[9]==0.
            # Zero and linear terms defined at 2008.5, km/s per year.
            # Only offsets differ among instruments.
            self.u[10:13]=[-9.,.005,.001 if 'curve' in self.tags else 0.]
        if 'smallA' in self.tags and model&1:
            # Free the lower mass bound only on A, while preserving
            # the B law. A spans roughly 0.03 to 10 MJ for 1 solar mass.
            if self.close:
                assert self.key=='g239'
                loA,hiA=.000075,.03
                self.u[9]=hiA;self.u[13]=loA
                l=self.meta[0]/(1+self.qrange[1]);u=self.meta[1]/(1+self.qrange[0])
                x=loA*l**(1/3)
                width=math.log(200.*hiA*u**(1/3)/x)
                self.u[28]+=math.log(width/math.log(hiA/loA))-math.log(self.bound[0][2]/math.log(100.))
                self.bound[0]=(14,x,width)
            else:
                loA,hiA=.03/(self.meta[2]*J),13./(self.meta[2]*J)
                self.bound[0]=(14,loA*self.meta[2]**(1/3),math.log(hiA/loA))
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        if self.u[11]>0.:
            x['mean_dvdt']=1.e3*w@m[:,60];x['mean_ddvdt']=1.e3*w@m[:,61]
        if self.close:
            x['B_lt75']=w@(m[:,5]<75.)
            x['B_lt80']=w@(m[:,5]<80.)
            x['A_near400']=w@(abs(m[:,4]/J-.400)<.04)
            # Explicit alternate conditional density for MA at fixed wide
            # q. Use as sensitivity to the stellar mass alone.
            lo,hi=self.meta[:2];mass=m[:,4]/J
            for sigma,label in [(.04,'wideM'),(.015,'tightM')]:
                norm=ndtr((hi/(1.+p[:,3])-.4)/sigma)-ndtr((lo/(1.+p[:,3])-.4)/sigma)
                y=w*mass*np.log(hi/lo)*np.exp(-.5*((mass-.4)/sigma)**2)/(sigma*np.sqrt(T)*norm)
                x[label+'_norm']=y.sum();y/=y.sum()
                x[label+'_ESS']=1./(y@y)
                for l,z in zip(['05','16','50','84','95'],q(m[:,5],y)):x[label+'_B'+l]=z
                x[label+'_B_lt80']=y@(m[:,5]<80.)
def reference(h,p):
    vals=list(a.prior_ref(h,p))
    if not len(h.rv):return vals
    b=vals[3];t,rv,s,j=h.rv.T
    inner=check.displacement(t,p,h.model,0)[1][:,2]*KV
    C=np.diag(s*s+p[49+j.astype(int)]**2)
    if h.close:
        # The radial component is the missing direction of a pair of
        # equal-length orthogonal vectors in three dimensions.
        u,d,v=np.linalg.svd(b[7:11].reshape(2,2))
        z=v[-1]*np.sqrt(max(0.,d[0]**2-d[1]**2))
        u=check.orbit(t,p[0]*Y,p[1],p[2])[1]@z*KV*p[3]/(1+p[3])/b[6]
        r=np.c_[rv-inner/b[6]-u,rv-inner/b[6]+u]
    else:
        r=(rv-inner)[:,None]
        if h.meta[9]>0:
            P,e,t0=h.meta[9:]
            A=check.orbit(t,P,e,-t0/P)[1]*P/T
            C=C+(40. if P<4 else 5.)**2*(A@A.T)
        if p[11]>0:
            dt=t/Y-p[10]
            A=np.c_[dt*p[11],.5*dt*dt*p[12]]
            C=C+A@A.T
    J0=np.eye(len(h.src))[j.astype(int)]
    # Orthogonal contrast projection eliminates each offset. Include
    # |J^T J|^{-1/2} for the original flat prior per instrument.
    Q=np.linalg.qr(J0,mode='complete')[0][:,len(h.src):]
    W=np.linalg.cholesky(Q.T@C@Q)
    q=np.linalg.solve(W,Q.T@r)
    ln=-.5*(Q.shape[1]*np.log(T)+np.linalg.slogdet(J0.T@J0)[1]+2*np.log(np.diag(W)).sum()+(q*q).sum(0))
    v=logsumexp(ln)-np.log(len(ln))
    vals[-3]=v;vals[-1]=vals[1]+vals[5]+vals[7]+v
    return vals
sr.Likelihood=Anchored
ce.Extended=Anchored
ce.reference=reference
a.O=O
def verify(c,j,n,rep=None):
    h=Anchored(c,j);rng=np.random.default_rng(sr.seed(c,j,1,56289))
    if rep is None:Z=rng.uniform(.015,.985,(16000,h.dim))
    else:
        with np.load(sr.root(c,j,rep)) as obs:
            ids=rng.choice(len(obs['w']),n,p=obs['w'])
            Z=obs['U'][ids];lk=obs['ll'][ids]
    count=0;errs=[]
    for index,z in enumerate(Z):
        value,p,o=h.get(z)
        if value<-1.e80:continue
        if rep is not None:assert abs(value-lk[index])<1.e-6
        r=reference(h,p)
        compare=[o[0],o[1],o[10:10+h.K],o[30:30+h.K],o[62:],o[49],o[9],o[8],value]
        err=[np.max(abs(x-y),initial=0.) for x,y in zip(compare,r)]
        assert max(err[:6]+err[7:8])<.00005,(c,j,err)
        # Both the absolute error near the posterior and a scale-aware
        # comparison far out in the tails are checked. Retain both.
        frac=err[6]/max(1.,abs(r[6]))
        for k in (6,8):
            assert err[k]<1.e-5+(0. if rep is not None else 2.e-9*abs(r[k])),(c,j,err,r[k],value)
        errs.append(err+[frac,abs(value)]);count+=1
        if count>=n:break
    assert count==n,(c,j,count)
    row=dict(case=c,model=j,n=count,sample='prior' if rep is None else rep,nhip=h.nhip,
            numbers=' '.join('%s=%d'%(x,(h.rv[:,3]==i).sum()) for i,x in enumerate(h.src)))
    row.update(dict(zip('chi gauss fit draw extra t velocity prior score rel_rv absolute'.split(),np.max(errs,axis=0))))
    print(c,j,count,row['score'],row['rel_rv'],flush=True)
    return row
def main():
    if sys.argv[1] in ('check','posterior'):
        cases=sys.argv[2].split(',')
        reps=[None] if sys.argv[1]=='check' else list(range(int(sys.argv[5])))
        rows=[verify(c,j,int(sys.argv[3]),r) for c in cases for r in reps for j in range(4)]
        write(HERE/sys.argv[4],rows)
    else:a.main()
if __name__=='__main__':main()
