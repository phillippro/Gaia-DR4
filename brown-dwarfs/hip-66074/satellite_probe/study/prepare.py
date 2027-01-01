"""Condition the four-body draws and draw randomized orientations for the compact test."""
import numpy as np
from scipy.special import softmax
from shared import ROOT,TABLE,RES,MJ,SITES,TEST,PERIODS,N,check,save,store,file_for,jobs
from posterior import Draws,table
from sample import quant

def draw(seed,site,days,w):
    # Stratify only the posterior draw, using a permutation independent of its weight.
    rng=np.random.default_rng(np.random.SeedSequence([867120,seed,site,days]))
    j=rng.permutation(len(w))
    c=np.cumsum(w[j]);c/=c[-1]
    q=j[np.searchsorted(c,(np.arange(N)+rng.random(N))/N,side="right")]
    assert (w[q]>0.).all()
    # Uniform position on the sphere and a uniform tangent velocity give the rotation-invariant law.
    e=rng.normal(size=(N,3));e/=np.linalg.norm(e,axis=1)[:,None]
    u=rng.normal(size=(N,3));u-=np.sum(e*u,axis=1)[:,None]*e
    u/=np.linalg.norm(u,axis=1)[:,None]
    return q,np.c_[np.full(N,site),np.ones(N),np.full(N,days),e,u]

def original(job,threads):
    f=ROOT/"parents"/job["name"]/("posterior_"+str(job["seed"])+".npz")
    d=Draws(f,threads)
    assert d.name==job["name"] and d.seed==job["seed"]
    assert d.post.mod.n==221 and d.post.mod.nr==136 and d.post.mod.d["gaian"]==165
    assert d.post.na and d.post.nb and d.post.light=="free"and d.post.bmass=="standard"
    assert d.post.bsearch=="g"+job["band"]and d.post.slow_only==(job["law"]=="S")
    idx,stat,ref,err=d.direct()
    dz,w,neff=d.weight(idx,stat)
    assert len(w)==job["count"]and abs(job["logW"]-d.info["logZ"]-dz)<1.e-8
    with np.load(d.directfile)as h:
        grid=h["grid_delta"]
        assert float(h["tol"])==1.e-7
    assert grid.shape==(len(idx),16)
    mod,p,r,_=d.get(idx)
    assert np.array_equal(p[:,19],p[:,28])
    v=table(p,r)
    np.testing.assert_allclose(v["mb"],p[:,1],atol=1.e-9)
    np.testing.assert_allclose(v["m2B"],p[:,18],atol=1.e-9)
    np.testing.assert_allclose(v["photoB"],v["arelB"]*(v["m2B"]/v["Mb_tot"]-p[:,19])*v["plxB"],atol=1.e-9)
    return d,idx,w,p,r,v,stat,grid

def selection(job,threads=1):
    d,idx,w,p,r,v,stat,grid=original(job,threads)
    pericenter=v["arelB"]*(1.-v["eB"])
    stats=[];chosen=[];trials=[]
    compact={}
    for site in SITES:
        mass=p[:,1]if site==1 else p[:,18]
        flux=1.-p[:,19]if site==1 else p[:,19]
        assert (mass>0.).all()and ((flux>0.)&(flux<1.)).all()
        for days in PERIODS:
            a=np.cbrt(mass/MJ*(days/365.25)**2)
            scale=a*flux/mass*v["plxB"]
            eligible=(mass>=11.)&(a<=.1*pericenter)
            ew=w*eligible
            total=ew.sum()
            pn=peak=0.
            if total>0.:
                ew/=total
                pa=np.bincount(idx//d.r,weights=ew)
                pn=1./(pa@pa);peak=pa.max()
                med=float(quant(scale,ew,[.5])[0])
            else:med=""
            if days in TEST and total>0.:
                take,base=draw(d.seed,site,days,ew)
                trials.append(base);chosen.extend(take)
            stats.append(dict(**job,host=site,days=days,eligible=int(eligible.sum()),prob=total,
                effective=pn,peak=peak,median_mas=med,all_scale_mas=quant(scale,w,[.5])[0],
                support=int(total>0. and pn>=100. and peak<.05)))
            compact[f"s{site}p{days}"]=eligible
    chosen=np.asarray(chosen,dtype=int)
    assert len(chosen)>0
    take=np.concatenate(trials)
    b=r[:,47:58].copy()
    data=dict(w=w,ix=idx,parent=idx//d.r,mass1=p[:,1],mass2=p[:,18],light2=p[:,19],
        plx=v["plxB"],pericenter=pericenter,**compact)
    store(file_for(job,"geometry"),**data)
    store(file_for(job,"states"),pick=chosen,idx=idx[chosen],parent=idx[chosen]//d.r,
        p=p[chosen],b=b[chosen],x=take,log4=(r[:,0]-r[:,5]+stat[:,0])[chosen],grid=grid[chosen])
    return stats

if __name__=="__main__":
    check()
    rows=[]
    for i,job in enumerate(jobs()):
        vals=selection(job)
        rows.extend(vals)
        print("Prepared",i+1,job["name"],job["seed"],"compact fractions",[(r["host"],r["days"],round(r["prob"],4),round(r["effective"]))for r in vals if r["days"]in TEST],flush=True)
    assert len(rows)==160
    save("eligibility",rows)
    print("Selected states from",sum(j["count"]for j in jobs()),"four-body orbits")

