"""Predict DR4 along-scan curvature without access to Gaia astrometry.

The additional seven bright systems use their original relative imaging
likelihood. The six complete-field systems use their field likelihoods.
OnlyHip means no Gaia sky rows. The Gaia radial velocities still enter.
"""
from compressed import *
from draws import *
import release_check as rc
more=['182488','33632','19467','174429','176535','112863','206505']
allids=IDs+more
def base_folder(k):
    if k=='182488':return ['main','slice','third']
    return ['shortarc' if k in more[4:] else 'added']
def where(k):return 'predict_gaia_'+k+'_onlyHip'
BasePosterior=sample.Posterior
class SoftChart(BasePosterior):
    # The weak-arc solution can have a least-squares optimum right on
    # an orbital boundary. Regularize the numerical chart only. The
    # Jacobian is recomputed in Proposal::apply for each noise draw.
    width=1.
    def __init__(self,m,h,scale=1.,preset='base',chart=None):
        if chart is None:
            W,raw=sample.problem(m,sample.reference_noise(m))
            z=m.w0
            width=np.array([90.,90.,20.,20.,12.,1.3,.4,34.,3.])*self.width
            def cost(x):return np.r_[raw(x),(x-z)/width]
            opt=sample.least_squares(cost,z,x_scale='jac',max_nfev=650)
            x=opt.x
            A=sample.tangent(m,x,cost)
            L=np.linalg.cholesky(np.linalg.inv(A.T@A))
            chart=sample.proposal(m,x,L,W,None)
            n=m.nw;u=n+n*n
            den=L/width[:,None]
            chart[u:u+n*n]+=(den.T@den).ravel()
            chart[u+n*n:u+n*n+n]+=den.T@((x-z)/width)
        super().__init__(m,h,scale,preset,chart)
def fit(k,r,go):
    sample.Posterior=SoftChart;SoftChart.width=[1.,1.7,.65][r]
    m=Trial(k,'onlyHip')
    p=sample.Posterior(m,'');jac=p.verify(n=410)
    assert jac<.0002
    rng=np.random.default_rng(62490+int(k)*3+r)
    path,meta=list(list_results(k,0,base_folder(k)))[r]
    with np.load(path) as f:
        x=f['x'][rng.choice(len(f['lw']),28,p=probability(f['lw']))]
    a=m.batch(x,'')[1]
    err=max(np.abs(np.array([m.dense(y[:m.nw],'',y[m.nw:]) for y in x])-a[:,[15,18]]).max(axis=0))
    assert err<1.e-4
    # A nonzero synthetic change to every Gaia position must leave this
    # posterior evaluation unchanged, after fitting the astrometric frame.
    g=config(k);g['yg'][:m.ng]+=rng.normal(size=m.ng)*13.
    other=Trial(k,'onlyHip',g);b=other.batch(x,'')[1]
    noGaia=abs(b[:,21]-a[:,21]).max()
    assert noGaia<2.e-5,noGaia
    result=dict(key=k,rep=r,ng=m.ng,nh=m.nh,nv=m.nr,check=err,jac=jac,unseen=noGaia,source=meta['seed'])
    if go:
        seed=70000000+30*int(k)+r
        sample.run(k,0,seed,750+r*45,['rwalk','rslice','rwalk'][r],[1.,.94,1.06][r],
                       folder=where(k),tol=.08,walks=68,instance=m)
        file=D/'outputs'/where(k)/(k+'_M0_'+str(seed)+'.npz')
        with np.load(file) as f:
            result.update(seed=seed,logZ=float(f['logz'][-1]),err=float(f['logzerr'][-1]),ess=ess(probability(f['lw'])))
    print(result,flush=True)
    write(('predbase_' if go else 'pbasecheck_')+k+'_'+str(r),[result])
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    if sys.argv[1]=='mac':
        sample.Posterior=SoftChart
        for k in more:
            m=Trial(k,'onlyHip')
            for w in [1.,1.7,.65]:
                SoftChart.width=w
                p=sample.Posterior(m,'');print(k,w,p.verify(n=400),flush=True)
    elif sys.argv[1] in ('check','fit'):
        r,i=divmod(ix,len(more));fit(more[i],r,sys.argv[1]=='fit')
