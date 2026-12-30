"""Relative positions from wavelength-dependent coherent visibility diagnostics.

A complex polynomial per baseline absorbs the smooth leakage. Compare a real
contrast per exposure, a complex amplitude per baseline (group delay), and a
common complex phase for each baseline across time. Fit neither orbits nor
parallax within these maps. Baseline projections and delays are in microns.
"""
from pathlib import Path
from groups import groups
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter
import numpy as np,csv,sys,json
D=Path(__file__).resolve().parent
FAC=1.e6*np.pi/180./3600000.
KEYS=['4747_59802','4747_59804','4747_60146','72946_59244','72946_59604','190406_59827','190406_60146','190406_60176','984_59876','4747_august']
def save(name,rows):
    with open(D/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
refs={r['hd']+'_'+r['mjd'].split('.')[0]:np.array([float(r['east']),float(r['north'])]) for r in csv.DictReader(open(D/'roberts_2026_table4.csv'))}
refs.update({'72946_59244':np.array([155.95,96.41]),'72946_59604':np.array([159.67,37.78])})
r=next(csv.DictReader(open(D/'stellar_prediction.csv')))
p=np.array(json.loads(r['pred']))
drift=(p[1]-p[0])*(59804.36666-59802.38655)/float(r['delta_t'])
alt0=refs['4747_60146']-(p[1]-p[0])
alts={'4747_59802':alt0,'4747_59804':alt0+drift,'4747_august':alt0}
refs['4747_59804']=refs['4747_59802']+drift;refs['4747_august']=refs['4747_59802']
def dat(key):
    with np.load(D/'fringes.npz') as z:
        def load(k):return {n.split('__')[1]:z[n] for n in z.files if n.split('__')[0]==k}
        if key!='4747_august':return load(key)
        a=load('4747_59802');b=load('4747_59804')
        return {k:np.concatenate([a[k],b[k]]) for k in a}
def parts(key):
    return [('',3,(2.045,2.405),'nominal'),('0',3,(2.045,2.405),'all_stars'),
             ('',2,(2.045,2.405),'quadratic'),('',4,(2.045,2.405),'quartic'),
             ('',3,(2.045,2.220),'blue'),('',3,(2.220,2.405),'red')]
class Score:
    def __init__(self,key,d,cfg):
        suffix,degree,band,tag=cfg
        self.tag=tag;self.key=key
        self.cx,self.cy=groups['4747_59802' if key=='4747_august' else key][2]
        self.u=d['u']*FAC;self.v=d['v']*FAC
        self.mid=np.mean(d['t'])
        self.bl=d['bl'];self.ids=d['id']
        self.shift=(self.u*drift[0]+self.v*drift[1])*(self.ids>=36) if key=='4747_august' else np.zeros_like(self.bl)
        x=self.l=d['x'];s=d['s'+suffix];data=d['d'+suffix]
        ok=(s>0)&(x>=band[0])&(x<=band[1])
        w=np.where(ok,1./np.maximum(s,1.e-20),0.)
        for i in range(len(s)):
            if not ok[i].any():continue
            w[i]=np.minimum(w[i],3.5*np.median(w[i,ok[i]]))
        V=np.stack([((x-2.2)*5.)**a for a in range(degree+1)],axis=2)
        self.w=w;self.Q=np.linalg.qr(w[:,:,None]*V)[0]
        self.z=self.project(data*w);self.k=2*np.pi/x
        self.tt=np.sum(w*w,axis=1)
        self.groups={a:(v[:,None]==np.unique(v)).T.astype(float) for a,v in [('file',self.ids),('phase',self.bl),('delay',np.arange(len(w))),('epoch',np.zeros(len(w)))]}
        self.centers=np.c_[self.u,self.v]
    def project(self,y):return y-(self.Q@(self.Q.transpose(0,2,1)@y[:,:,None]))[:,:,0]
    def raw(self,xy,z=None):
        p=self.centers@xy+self.shift
        A=self.project(self.w*np.exp(-1j*p[:,None]*self.k))
        v=(A.conj()*(self.z if z is None else z)).sum(1)
        s=np.maximum((abs(A)**2).sum(1),self.tt*1.e-8)
        return v,s
    def interpolate(self,X,Y,z=None):
        # Precompute one-dimensional delay profiles once per baseline, then
        # interpolate across the two-dimensional sky grid.
        values=[];weight=[];Z=self.z if z is None else z
        for j,(u,v,o) in enumerate(zip(self.u,self.v,self.shift)):
            d=u*X+v*Y+o
            g=np.arange(d.min()-.012,d.max()+.024,.012)
            A=np.exp(1j*np.outer(g,self.k[j]))
            amp=A@(Z[j]*self.w[j]);sig=self.tt[j]-(abs(A@(self.Q[j]*self.w[j,:,None]))**2).sum(1)
            values.append(np.interp(d,g,amp));weight.append(np.interp(d,g,np.maximum(sig,1.e-8*self.tt[j])))
        return np.array(values),np.array(weight)
    def score(self,mode,C,V,inc=None,units=False):
        group=self.groups[mode]
        if inc is not None:group=group*inc[None,:]
        a=group@C;b=group@V
        r=(np.maximum(0.,a.real) if mode in ('file','epoch') else abs(a))**2/np.maximum(b,1.e-20)
        return r if units else r.sum(0)
    def peaks(self,mode,X,Y,C,V,inc=None):
        u=self.score(mode,C,V,inc)
        k=np.flatnonzero(u==maximum_filter(u.reshape(self.shape),size=5).ravel())
        ix=k[np.argsort(-u[k])]
        return np.column_stack([X[ix],Y[ix],u[ix]])
    def refine(self,mode,xy,inc=None):
        f=lambda v:-self.score(mode,*self.raw(v),inc)
        fit=minimize(f,xy,method='Nelder-Mead',options={'xatol':2.e-5,'fatol':2.e-6,'maxiter':120})
        return np.r_[fit.x,-fit.fun]
    def solve(self,mode,X,Y,C,V,ref,alt):
        candidates=self.peaks(mode,X,Y,C,V)[:6]
        pts=np.array([self.refine(mode,a[:2]) for a in candidates])
        best=pts[pts[:,2].argmax()];xy=best[:2]
        other=pts[np.linalg.norm(pts[:,:2]-xy,axis=1)>1.5]
        r=dict(key=self.key,variant=self.tag,mode=mode,files=len(np.unique(self.ids)),nrow=len(self.bl),
            east=xy[0],north=xy[1],score=best[2],gap=best[2]-np.max(other[:,2]) if len(other) else '',
            distance=np.linalg.norm(xy-ref),ref_e=ref[0],ref_n=ref[1],at_ref=self.score(mode,*self.raw(ref)))
        if alt is not None:r.update(alt_e=alt[0],alt_n=alt[1],alt_dist=np.linalg.norm(xy-alt),at_alt=self.score(mode,*self.raw(alt)))
        if self.tag=='nominal':
            for k,v in [('file',self.ids),('baseline',self.bl)]:
                g=np.unique(v)
                if len(g)<=1:continue
                loc=np.array([self.peaks(mode,X,Y,C,V,v!=j)[0,:2] for j in g])
                r.update({k+'_near1':int((np.linalg.norm(loc-xy,axis=1)<1.5).sum()),k+'_n':len(g),
                    k+'_near_ref':int((np.linalg.norm(loc-ref,axis=1)<1.5).sum()),k+'_max':np.max(np.linalg.norm(loc-xy,axis=1))})
                if alt is not None:r[k+'_near_alt']=int((np.linalg.norm(loc-alt,axis=1)<1.5).sum())
        return r
    def boot(self,X,Y,C,V,ref,alt,rng,n=2048):
        vals=self.score('file',C,V,units=True)
        # Cluster the records by exposure and retain the 2022 night sizes.
        r=np.unique(self.ids);sets=[np.arange(len(r))]
        if self.key=='4747_august':sets=[np.flatnonzero(r<36),np.flatnonzero(r>=36)]
        counts=np.zeros((n,len(r)))
        for ii in sets:counts[:,ii]=rng.multinomial(len(ii),np.ones(len(ii))/len(ii),size=n)
        ndx=np.concatenate([(W@vals).argmax(1) for W in np.array_split(counts,32)])
        out=dict(key=self.key,n=n,tolerance=1.5,ref=np.mean(np.hypot(X[ndx]-ref[0],Y[ndx]-ref[1])<1.5))
        if alt is not None:out['alt']=np.mean(np.hypot(X[ndx]-alt[0],Y[ndx]-alt[1])<1.5)
        return out
def run(it):
    key=KEYS[it];d=dat(key)
    ref=refs[key];alt=alts.get(key);result=[];rng=np.random.default_rng(923381+it)
    for cfg in parts(key):
        m=Score(key,d,cfg)
        g=np.arange(-26.,26.01,.32)
        X,Y=np.meshgrid(m.cx+g,m.cy+g)
        m.shape=X.shape;X=X.ravel();Y=Y.ravel()
        C,V=m.interpolate(X,Y)
        for mode in ['file','delay','phase','epoch']:
            r=m.solve(mode,X,Y,C,V,ref,alt);result.append(r)
            print(key,m.tag,mode,round(r['east'],2),round(r['north'],2),round(r['distance'],2),flush=True)
        if m.tag=='nominal':
            boot=m.boot(X,Y,C,V,ref,alt,rng)
            save('bootstrap_'+key,[boot])
            if key.startswith('4747'):
                ix=np.arange(m.shape[0])[::2]
                np.savez_compressed(D/('map_'+key+'.npz'),x=X.reshape(m.shape)[0,ix],y=Y.reshape(m.shape)[ix,0],ref=ref,
                    **{'map_'+mo:m.score(mo,C,V).reshape(m.shape)[::2,::2] for mo in ('file','delay','phase')})
    save('peaks_'+key,result)
if __name__=='__main__':run(int(sys.argv[1]))

