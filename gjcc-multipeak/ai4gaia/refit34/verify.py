"""Direct dense covariance vs projected Kepler marginal likelihood and data integrity."""
from joint import *
import tempfile,subprocess,sys

def check_dense(sid):
    d=Data(sid)
    W=d.wh
    V=np.linalg.inv(W.T@W)
    def ln(V):
        Z=np.linalg.inv(V)
        g=d.X.T@Z@d.X
        beta=np.linalg.solve(g,d.X.T@Z@d.y)
        y=d.y-d.X@beta
        return d.robust(y@Z@y)-.5*(np.linalg.slogdet(V)[1]+np.linalg.slogdet(g)[1])
    u=np.array([[.72,.77,.4,.6],[.80,.34,.31,.54],[.99,.15,.8,.75]])
    test=d.loglike(u)
    direct=[ln(V+r*r*H.T@H)-ln(V) for r,H in zip(elements(u)[3],d.design(u))]
    np.testing.assert_allclose(direct,test,atol=1e-6,rtol=1e-8)
    # Check a sky orbit and its RV basis against the velocity of the line of sight.
    ds=d.draw(u,np.random.default_rng(42))
    P,e,M,r,k,alpha,ci,w,node=ds[:,:9].T
    A=alpha*(np.cos(node)*np.cos(w)-np.sin(node)*np.sin(w)*ci)
    B=alpha*(np.sin(node)*np.cos(w)+np.cos(node)*np.sin(w)*ci)
    np.testing.assert_allclose(np.c_[A,B],ds[:,14:16],atol=1e-8)
    def los(t):
        x,y=ellipse(u,np.array([t]))
        return x[:,0]*np.sin(w)+y[:,0]*np.cos(w)
    step=1.e-5
    vel=(los(step)-los(-step))/(2*step)*P/365.25*np.sqrt(1-e*e)/(2*np.pi)
    np.testing.assert_allclose(vel,rvshape(ds,np.zeros(1))[:,0],atol=1.e-7)
def main():
    for i in (9,12,17,33):check_dense(list(DATA)[i-1])
    a=pd.read_csv('fits.csv',dtype={'source_id':str})
    b=pd.read_csv('targets.csv',dtype={'source_id':str})
    assert list(DATA)==list(a.source_id)==list(b.source_id)
    assert a.n_al.sum()==2858 and a.n_rv.sum()==704 and a.used_rv.sum()==698
    assert a.ess_min.min()>5000 and a.ess_rv.min()>1500 and a.zrange.max()<.1
    assert (a.P16_d<a.P50_d).all() and (a.P50_d<a.P84_d).all()
    assert set(b[b.group=='V'].idx)=={12,17}
    assert (pd.read_csv('catalogues/hip_neighbors.csv').within_10arcsec_at_gaia==0).all()
    assert pd.read_csv('catalogues/openorbit.csv').matched.sum()==6
    with tempfile.TemporaryDirectory() as path:
        subprocess.run([sys.executable,'systematics.py','epoch.json.gz','--controls','common_mode.csv','--out',path],check=True)
        t=pd.read_csv('systematics.csv')
        pd.testing.assert_frame_equal(t,pd.read_csv(Path(path)/'systematics.csv'),rtol=1e-5,atol=1.e-5)
    print('Dense marginalization, dynamics, IDs, counts, controls and convergence checks passed.')
if __name__=='__main__':main()
