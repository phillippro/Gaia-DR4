"""Independent calculations using inverse covariance matrices, contrasts, and initial families."""
import argparse,json,math
from statistics import NormalDist
import numpy as np
from scipy.linalg import helmert
from shared import ROOT,MJ,N,TEST,SITES,PERIODS,REF,read,rows,save,check,digest,jobs,file_for
from measurements import inputs
def counts(keys,w):
    a=np.bincount(keys,weights=w)
    a/=sum(a)
    return 1./np.dot(a,a),max(a)
def f(v,key):
    return np.array([float(r[key])for r in v])
def numerics(j,trials,d,inv):
    """Eliminate relative RV offsets by independent contrasts and use the actual covariance of the zero point."""
    seed=j["seed"]
    with np.load(file_for(j,"trajectories")) as a:
        assert str(a["sha"])==digest(file_for(j,"states").read_bytes())
        y=a["y4"];z=a["y5"]
    with np.load(file_for(j,"states"))as a:
        grid=a["grid"]
        b=a["b"];p=a["p"]
    n=len(p)
    assert len(trials)==n
    tables=d["observations"]
    rc=tables[:,-1]-y[:,:221]-tables[:,5]*np.where(tables[:,0]==0,b[:,4,None],b[:,9,None])
    dy=z-y
    rv=np.zeros(n);dv=np.zeros(n)
    for k in range(5):
        ix=d["rv"][:,1]==k
        nr=sum(ix);assert nr>0
        r=d["rv"][ix,3]-y[:,221:][:,ix]
        if k:r+=p[:,2,None]
        h=dy[:,221:][:,ix]
        C=helmert(nr) if k else np.eye(nr)
        for i in range(n):
            V=np.diag(d["rv"][ix,4]**2+p[i,20+k]**2)
            if not k:V+=700.**2
            q=C.T@np.linalg.solve(C@V@C.T,C@h[i])
            dv[i]+=h[i]@q;rv[i]+=(r[i]-.5*h[i])@q
    gaia=[];field=[];gain=[]
    for matrix in inv:
        u=dy[:,:221]@matrix
        g=u*dy[:,:221]
        gaia.append(g[:,:165].sum(axis=1))
        field.append(g[:,165:].sum(axis=1))
        gain.append(((rc-.5*dy[:,:221])*u).sum(axis=1)+rv)
    use=list(range(16))if j["law"]=="U"else [9,12,15]
    expected=[]
    normal=NormalDist();cut=normal.inv_cdf(.99)
    for i in range(n):
        g=grid[i,use].copy();g-=max(g)
        wc=[math.exp(s)for s in g]
        def mean(v):return math.fsum(w*x for w,x in zip(wc,v))/math.fsum(wc)
        dg=[gaia[k][i]for k in use]
        df=[field[k][i]for k in use]
        d2=[gaia[k][i]+field[k][i]+dv[i]for k in use]
        pw=[normal.cdf(math.sqrt(a)-cut)for a in d2]
        pg=[normal.cdf(math.sqrt(a)-cut)for a in dg]
        ratio=mean([math.exp(gain[k][i])for k in use])
        expected.append([math.log(ratio),math.sqrt(mean(d2)),math.sqrt(mean(dg)),math.sqrt(mean(df)),math.sqrt(dv[i]),mean(pw),mean(pg),min(pw),max(pw)])
    actual=np.array([f(trials,k) for k in "log_ratio d d_gaia d_field d_rv power power_gaia worst_cell_power best_cell_power".split()]).T
    err=abs(actual-np.array(expected))
    assert np.max(err)<1.e-8,np.max(err,axis=0)
    return err

def examine(j,trials,d,inv):
    seed=j["seed"];name=j["name"]
    q=ROOT/"parents"/name
    orig=next(v for v in read(REF/"runs.csv")if int(v["seed"])==seed)
    with np.load(q/f"posterior_{seed}.npz")as a:
        families=a["roots"]
        logZ=json.loads(str(a["info"]))["logZ"]
        weights=a["weights"]
        repeat=len(weights)//len(families)
    with np.load(q/f"gravity_{seed}.npz")as a:
        idx=a["idx"];stat=a["stat"]
        scores=a["grid_delta"]
    assert repeat==2 and np.array_equal(idx,np.flatnonzero(weights>0))
    posterior=weights[idx]*np.exp(stat[:,0])
    assert abs(logZ+math.log(posterior.sum())-j["logW"])<1.e-9
    posterior/=posterior.sum()
    roots=families[idx//repeat]
    np.testing.assert_allclose(counts(roots,posterior),[float(orig["root_ess"]),float(orig["peak_root"])],atol=1.e-8,rtol=0.)
    with np.load(file_for(j,"geometry"))as z:
        a={key:z[key]for key in z.files}
    with np.load(file_for(j,"states"))as s:
        q=s["pick"];x=s["x"];p=s["p"]
        assert np.array_equal(s["grid"],scores[q])
        assert np.array_equal(s["idx"],idx[q])
        assert np.array_equal(s["parent"],idx[q]//repeat)
    np.testing.assert_allclose(a["w"],posterior,atol=1.e-13,rtol=1.e-10)
    assert np.array_equal(a["ix"],idx)and np.array_equal(a["parent"],idx//repeat)
    assert np.array_equal(a["mass1"][q],p[:,1])and np.array_equal(a["mass2"][q],p[:,18])
    assert np.array_equal(a["light2"][q],p[:,19])and np.array_equal(p[:,19],p[:,28])
    assert (x[:,1]==1.).all()
    for z in [x[:,3:6],x[:,6:9]]:
        np.testing.assert_allclose((z*z).sum(axis=1),1.,rtol=0.,atol=1.e-12)
    assert np.max(abs((x[:,3:6]*x[:,6:9]).sum(axis=1)))<1.e-12
    vals=[v for v in rows("eligibility")if int(v["seed"])==seed]
    errors=numerics(j,trials,d,inv)
    out=[]
    for v in vals:
        h=int(v["host"]);days=int(v["days"])
        mass=a[f"mass{h}"]
        cube=mass/MJ*(days/365.25)**2
        ok=(mass-1.>=10.)&(cube<=(.1*a["pericenter"])**3)
        assert np.array_equal(ok,a[f"s{h}p{days}"])
        assert sum(ok)==int(v["eligible"])
        w=posterior*ok
        assert abs(w.sum()-float(v["prob"]))<1.e-10
        if not w.sum():continue
        neff,peak=counts(idx//repeat,w)
        np.testing.assert_allclose([neff,peak],[float(v["effective"]),float(v["peak"])],rtol=1.e-10)
        if days not in TEST:continue
        i=np.where((x[:,0]==h)&(x[:,2]==days))[0]
        assert len(i)==N and ok[q[i]].all()
        group=[trials[l]for l in i]
        assert all(int(t["host"])==h and int(t["days"])==days for t in group)
        for k,z in (("pick",q[i]),("original_row",idx[q[i]]),("parent",idx[q[i]]//repeat)):
            assert np.array_equal(f(group,k),z)
        np.testing.assert_allclose(f(group,"a_au")**3,cube[q[i]],rtol=1.e-10,atol=1.e-20)
        r,top=counts(roots,w);rt,mt=counts(roots[q[i]],np.exp(f(group,"log_ratio")))
        out.append(dict(law=j["law"],band=j["band"],seed=seed,host=h,days=days,
             families=r,largest_family=top,trial_families=rt,trial_largest=mt,distinct_trials=len(set(idx[q[i]])),
             delta_ln=max(errors[i,0]),delta_d=errors[i,1:5].max(),delta_power=errors[i,5:].max()))
    return out

if __name__=="__main__":
    check()
    d=inputs("g",sky="gpGrid")
    matrices=[np.linalg.inv(v)for v in d["covariance"]]
    alltrials=rows("trials")
    result=[]
    for j in jobs():
        t=[v for v in alltrials if int(v["seed"])==j["seed"]]
        result+=examine(j,t,d,matrices)
        print("Verified",j["seed"],len(t),flush=True)
    assert len(result)==64
    save("validation",result)
