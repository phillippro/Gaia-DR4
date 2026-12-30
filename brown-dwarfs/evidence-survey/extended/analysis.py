"""Additional paired Gaia systems. Reuse the directly verified paired engine.
The original sample and output directories are kept separate.
"""
from pathlib import Path
import sys,os
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'paired'))
import likelihood as ll
import extended as ex
import check,check_extended as ce
import search as sr
from likelihood import read,write,parse,J,KV,T,Y,math,np,logsumexp
I=HERE/'input';O=HERE/'results'
LIST=read(HERE/'targets.csv')
CATA={r['source_id']:r for r in read(I/'perspective.csv')}
COND={r['key']:r for r in read(I/'nss.csv')}
ll.SYSTEMS.update({r['key']:r for r in LIST});ll.GA.update(CATA)
ll.CLOSE.update(r['key'] for r in LIST if r['group']=='close')
ll.SCALES.update({r['key']:(float(r['fiducial_A_solar']),float(r['fiducial_B_jupiter'])) for r in LIST})
ll.D=ex.D=I
fn=ll.lib
ll.lib=lambda:fn('pairs14.so')
original=ll.setup
def setup(case):
    key,tags=parse(case)
    info=original(case)
    m=info[-1]
    if 'nss' in tags:
        q=COND[key]
        if key=='v478' and 'spectral' in tags:
            raise ValueError('use catalogue ephemeris')
        m[9:12]=ll.qrow(q,'period','eccentricity','t_periastron')
    if key=='g239':
        # Total mass range includes the independently inferred A mass.
        m[:2]=[.12,.85]
    return info
ll.setup=setup
class Fit(ex.Extended):
    def __init__(self,case,model=0):
        super().__init__(case,model)
        if not self.close:return
        # q and total mass are free. The proposal in angular amplitude
        # must contain all allowed physical fractions for both A and B.
        if self.key=='g239':
            self.prange=(50.,3000.)
            self.qrange=(.05,.95)
        elif self.key in ('lsr','j0429','j0428'):
            self.prange=(10.,900.)
            self.qrange=(.08,1.6)
        elif self.key=='den2200':
            self.prange=(90.,3500.)
        self.u[28]=0.;self.bound=[]
        q0,q1=self.qrange
        for j in self.planets:
            lo=self.meta[0]*(q0/(1.+q0) if j else 1./(1.+q1))
            hi=self.meta[1]*(q1/(1.+q1) if j else 1./(1.+q0))
            amin=.001*lo**(1./3.)
            width=np.log(200.*self.u[29]*hi**(1./3.)/amin)
            self.u[28]+=np.log(width/np.log(self.u[29]/.001))
            self.bound.append((14+7*j,amin,width))
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        if self.close and len(self.rv):
            x['node_branch']=w@m[:,61]
        if self.meta[9]>0 and len(self.rv):
            x.update(orbital_period=self.meta[9],vcos=w@m[:,53],vsin=w@m[:,54])
sr.Likelihood=Fit
sr.ROOT=HERE.parent/'outputs'/'extended'
sr.S=O
ce.Extended=Fit
prior_ref=ce.reference
def independent(h,p):
    # Dense sky covariance & QR solve plus an independent velocity
    # calculation via SVD and a correlated covariance for the NSS terms.
    z=list(prior_ref(h,p))
    if not len(h.rv):return z
    assert len(h.src)==1
    b=z[3];t,rv,s,channel=h.rv.T
    inner=check.displacement(t,p,h.model,0)[1][:,2]*KV
    C=np.diag(s*s+p[49]**2)
    if h.close:
        # The missing third row of an orthogonal pair has direction
        # equal to the right singular vector with smaller singular value.
        a,e,V=np.linalg.svd(b[7:11].reshape(2,2))
        B=np.sqrt(max(0.,e[0]**2-e[1]**2))*V[-1]
        v=check.orbit(t,p[0]*Y,p[1],p[2])[1]@B*KV*p[3]/(1.+p[3])/b[6]
        W=np.stack([rv-inner/b[6]+v,rv-inner/b[6]-v])
    else:
        W=(rv-inner)[None,:]
        if h.meta[9]>0:
            P,ec,T0=h.meta[9:]
            A=check.orbit(t,P,ec,-T0/P)[1]*P/T
            C=C+(40. if P<4 else 5.)**2*(A@A.T)
    L=np.linalg.cholesky(C);w=np.linalg.solve(L,np.ones(len(t)))
    x=np.linalg.solve(L,W.T)
    u=x-w[:,None]*(w@x/(w@w))
    y=-.5*((len(t)-1)*np.log(T)+2.*np.log(np.diag(L)).sum()+np.log(w@w)+(u*u).sum(0))
    r=logsumexp(y)-math.log(len(y))
    z[-1]+=r-z[-3];z[-3]=r
    return z
ce.reference=independent
def main():
    O.mkdir(exist_ok=True)
    action=sys.argv[1];idx=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    cases=sys.argv[2].split(',')
    if action=='check':
        write(HERE/sys.argv[4],ce.run(cases,int(sys.argv[3])))
    elif action=='estimate':
        i=idx//4
        sr.one(cases[i%len(cases)],idx%4,i//len(cases)+int(sys.argv[4]),int(sys.argv[3]))
    elif action=='bridge':
        sr.bridge(cases[idx%len(cases)],idx//len(cases)+int(sys.argv[4]),int(sys.argv[3]))
    else:raise ValueError(action)
if __name__=='__main__':main()
