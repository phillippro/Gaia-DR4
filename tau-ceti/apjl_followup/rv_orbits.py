"""Independent velocity-only ephemerides for the positive controls.

Allow separate velocity zero points and use the same fixed error scales as
the common-orbit calculation. Search over the period, e and mean anomaly,
fitting the two RV coefficients analytically. A broad sensitivity for the
catalogue-only candidate is exploratory. These are not blind discoveries.
"""
from joint import *
from time import monotonic
from scipy.optimize import least_squares
from kepler import rvorbit
from functools import partial
class VelocityOrbit:
    def __init__(self,blocks):
        self.blocks=blocks
        self.epoch=np.mean(np.concatenate([q.t for q in blocks]))
        self.y=np.concatenate([q.u for q in blocks])
    def __call__(self,x,full=False):
        P,e,M=x
        d=[]
        for b in self.blocks:
            E=Esolve(TWOPI*(b.t-self.epoch)/P+M,e)
            A=rvorbit(E,e)
            d.append(b.clean(A))
        mat=np.vstack(d)
        coef,v=linear(mat,self.y)
        if not full:return v
        ep=(M-TWOPI*self.epoch/P+np.pi)%TWOPI-np.pi
        w=np.degrees(np.arctan2(coef[1],coef[0]))%360
        return dict(P=P,e=e,t0=-P*ep/TWOPI,omega=w,K=np.linalg.norm(coef),
           x=coef[0],y=coef[1],gain=self.y@self.y-v@v,loss=v@v,unfit=self.y@self.y)
    def grid(self,lo,hi,emax):
        w=TWOPI*np.arange(10)/10.
        n=max(31,int((hi-lo)/2.5)+1)
        mesh=np.array(np.meshgrid(np.linspace(lo,hi,n),[.02,.22,.45,.68,emax-.01],w,indexing='ij')).reshape(3,-1).T
        a=[]
        for j in range(0,len(mesh),192):
            P,e,M=mesh[j:j+192].T[:,:,None]
            H=np.zeros((len(P),2,2));b=np.zeros((len(P),2))
            for block in self.blocks:
                E=Esolve((TWOPI*(block.t-self.epoch))/P+M,e)
                B=rvorbit(E,e).transpose(1,0,2)
                A=block.clean(B.reshape(len(block.t),-1)).reshape(B.shape).transpose(1,0,2)
                H+=A.transpose(0,2,1)@A
                b+=A.transpose(0,2,1)@block.u
            a.extend(np.sum(b*np.linalg.solve(H,b[...,None])[...,0],axis=1))
        return mesh[np.argsort(-np.array(a))]
def search(blocks,lo,hi,emax,r):
    fn=VelocityOrbit(blocks)
    trials=fn.grid(lo,hi,emax)
    starts=[np.array([np.clip(r.P,lo,hi),min(r.e,emax),TWOPI*(fn.epoch-r.t0)/r.P%TWOPI])]
    for g in trials:
        if any(abs(g[0]-p[0])<.025*(hi-lo) and abs(g[1]-p[1])<.28 and abs(np.sin(.5*(g[2]-p[2])))<.5 for p in starts):continue
        starts.append(g)
        if len(starts)>=22:break
    fits=[]
    for x in starts:
        r0=least_squares(fn,x,bounds=([lo,0.,-np.inf],[hi,emax,np.inf]),x_scale='jac',ftol=1e-11,xtol=1e-11,max_nfev=260)
        fits.append(fn(r0.x,True))
    best=min(fits,key=lambda v:v['loss'])
    best.update(n_starts=len(starts),repeats=sum(v['loss']<best['loss']+1.e-4 for v in fits),lo=lo,hi=hi,emax=emax)
    raw=[]
    j=0
    for b in blocks:
        V=velmat(b.t+EPOCH,best['P'],best['e'],best['t0'])
        f=V@np.array([best['x'],best['y']])
        m=b.project(f)
        res=b.r0-m
        j+=b.whiten(res)@b.whiten(res)
        best[b.key+'_rms']=np.std(res)
        best[b.key+'_n']=len(res)
        raw.append(pd.DataFrame(dict(block=b.key,id=b.id,era=b.era,t=b.t+EPOCH,phase=((b.t-best['t0'])/best['P'])%1.,
                          value=res+f,model=f,error=b.sig,dev=res)))
    np.testing.assert_allclose(j,best['loss'],atol=2.e-5)
    return best,pd.concat(raw,ignore_index=True)
def main():
    rows=[];pts=[]
    for label,lo,hi in [('HD 33564',330.,450.),('HD 113337',260.,390.),('HD 128198',310.,410.)]:
        r=labels()[label]
        groundblock=rvground(r)
        g=rvspace(r)
        data=[([g],False)]
        if groundblock is not None:
            data=[([groundblock],False),([groundblock,g],False)]+data
            if label=='HD 113337':data.append(([rvground(r,'slope')],True))
        for blocks,slope in data:
            key=''.join(b.key for b in blocks)
            best,points=search(blocks,lo,hi,.85,r)
            spec=dict(label=label,blocks=key,trend=slope)
            rows.append(dict(**spec,**best))
            pts.append(points.assign(**spec))
            print(label,key,slope,np.round([best[c] for c in ['P','e','K','omega','gain','repeats']],3))
            if key=='V' and label=='HD 33564':
                t=out('elodie_fit').iloc[0]
                np.testing.assert_allclose([best['P'],best['K']],[t.P,t.K],rtol=.015)
    save('rv_orbits',rows,16)
    save('rv_orbit_points',pd.concat(pts,ignore_index=True),17)
if __name__=='__main__':main()
