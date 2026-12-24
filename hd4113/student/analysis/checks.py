"""Independent input and coordinate checks for the student exercise."""
import os
import sys
from functools import lru_cache
import hashlib
import numpy as np
from scipy.linalg import block_diag
from projection import DATA, FITS, ROOT, WORK, folder, cartesian, inputs, load_draws, polar, read, tilt, relative, FORECAST


@lru_cache(None)
def matrix(case):
    """Reassemble the public inputs and match their bytes to the fitted model."""
    os.environ["HD4113_DATA"]=str(WORK/"hip2/public")
    sys.path.insert(0,str(ROOT.parent/"calibration/coralie"))
    from dataset import assemble
    from published import FITSPEC

    m=inputs(case)
    name,target,labels=FITSPEC[case]
    assert name==folder(case).name and labels==m["labels"]
    model=assemble("public_esa",target)
    a=model.rows
    cov=np.asarray(m["image_cov"])
    np.testing.assert_array_equal(cov,model.meta["image_cov"])
    np.testing.assert_array_equal(a[a[:,1]==3,2],np.ravel(m["xy"]))
    np.testing.assert_array_equal(a[a[:,1]==3,0],np.repeat(m["days"],2))
    digest=hashlib.sha256(a.tobytes()+cov.tobytes()).hexdigest()
    assert digest==m["matrix_sha256"]==read(folder(case)/"config.json")["matrix"]
    np.testing.assert_array_equal(np.bincount(a[:,1].astype(int)), [459,679,97,2*len(labels)])
    np.linalg.cholesky(cov)
    return a,cov


def h2():
    """Rebuild the shared covariance from H2 injection summaries and floors."""
    recoveries=read(DATA/"h2.json")
    cov = np.zeros((8,8))
    mode = np.zeros((8,5))  # pupil, scale and three seasonal north terms
    for j, night in enumerate(recoveries):
        sl=slice(2*j,2*j+2)
        xy=np.array(night["en_mas"])
        np.testing.assert_array_equal(xy,inputs("H")["xy"][j])
        bias=np.asarray(night["bias_en_mas"])
        C=np.asarray(night["cov_mas2"])
        np.linalg.cholesky(C)
        center = 1.6 if j in [1,2] else 3.
        cov[sl,sl] = C+np.outer(bias,bias)+(center**2+1.5**2)*np.eye(2)
        tang = np.array([xy[1],-xy[0]])*np.pi/180.
        mode[sl,0] = .11*tang
        mode[sl,1] = .020*xy/night["scale"]
        mode[sl,[2,3,3,4][j]] = [.052,.063,.063,.051][j]*tang
    return cov+mode@mode.T


def literature():
    blocks=[]
    for j,(r,p,sr,sp) in enumerate([(513.,41.2,6.,.6),(535.,41.3,3.,.4)]):
        np.testing.assert_allclose(cartesian(r,p),inputs("L")["xy"][j],atol=1.e-9)
        J=np.stack([cartesian(1.,p),cartesian(r*np.pi/180,p+90)],axis=1)
        blocks.append(J@np.diag([sr**2,sp**2])@J.T)
    return block_diag(*blocks)


def gravity(ind=.10, common=.10):
    """Formal 2-D errors plus per-night and shared isotropic calibration errors."""
    blocks=[]
    for jd,e,se,n,sn,c in inputs("W")["GRAVITY"]:
        blocks.append([[se**2,se*sn*c],[se*sn*c,sn**2]])
    return block_diag(*blocks)+ind**2*np.eye(4)+common**2*np.tile(np.eye(2),(2,2))


def audit(cases=FITS):
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    H=inputs("H")
    hcov,lcov,gcov=h2(),literature(),gravity()
    ref={"H":block_diag(hcov,gcov),"L":block_diag(lcov,gcov),"W":gcov}
    base=None
    ref["S"]=ref["H"]
    for k in cases:
        m=inputs(k)
        for key in ["input_sha256","tie","applied","n_rv","n_groups","reference_jd","rv_source","hip_source","GRAVITY"]:
            assert m[key]==H[key], (key,k)
        assert m["rv_source"]=="public_esa" and m["hip_source"]=="ESA Java 2014"
        a,C=matrix(k)
        if k=="S":
            refrows=matrix("H")[0]
            np.testing.assert_array_equal(np.argwhere(a!=refrows),[[1235,2],[1236,2]])
            radius=np.linalg.norm(refrows[1235:1237,2])
            np.testing.assert_allclose(a[1235:1237,2],cartesian(radius,41.3),atol=1e-9,rtol=0)
        if base is None:
            base=a[a[:,1]!=3]
        np.testing.assert_array_equal(base,a[a[:,1]!=3])
        np.testing.assert_allclose(C,ref[k],atol=1.e-11,rtol=1.e-12)
        summary=read(folder(k)/"summary.json")
        assert summary["input"]==m
        assert hashlib.sha256((folder(k)/"summary.json").read_bytes()).hexdigest()==(
            folder(k)/"complete").read_text().strip()
        d=load_draws(k)
        assert all(a.shape==(19200,) and np.isfinite(a).all() for a in d.values())
        np.testing.assert_allclose(tilt(d),d["mutual"],atol=1e-10,rtol=0)
        for name in ["m_b","i_b","i_C","m_C","P_C","e_C","mutual","J_Hip"]:
            q=summary["diagnostics"][name]["q"]
            assert abs(np.median(d[name])-q[2])<.05*(q[3]-q[1]),(name,k)
        assert abs(np.mean(d["mutual"]>90.)-summary["probabilities"]["retrograde"])<.01
        with np.load(folder(k)/"param_draws.npz") as f:
            raw=f["p"].reshape(-1,23)
        # Direct snapshot from sampled separation and PA at the state epoch.
        # Compare the outer orbit alone to avoid hiding an inner reflex sign.
        from projection import orbit_en
        np.testing.assert_allclose(orbit_en(d,"C",m["reference_jd"])[:,0],
                                   cartesian(raw[:,7],np.rad2deg(raw[:,8])),rtol=0,atol=3e-8)
        # Check the direction on the sky by differencing the projected orbit.
        a=orbit_en(d,"C",[FORECAST-1,FORECAST+1])
        pa=polar(a)[1]
        assert np.array_equal(pa[:,1]>pa[:,0],d["i_C"]<90.)
    h=base[base[:,1]==2]
    g=base[base[:,1]==1]
    assert np.unique(g[:,4]).size==77 and np.unique(h[:,4]).size==30
    np.testing.assert_allclose(H["tie"]["hip_minus_dr4"],H["applied"])
    rms=float(np.mean((h[:,11:]@H["applied"])**2)**.5)
    assert abs(rms-.79105171)<1e-7
    return {"non_imaging_rows":len(base),"hip_correction_rms_mas":rms,
            "covariances_rebuilt":list(cases),"tilt_and_projection_draws_checked":19200*len(cases)}


if __name__=="__main__":
    print(audit())
