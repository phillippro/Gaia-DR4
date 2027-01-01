"""Estimate conditional integral ratios, known-model power and run diagnostics."""
from collections import defaultdict
from itertools import product
import math
import numpy as np
from scipy.special import logsumexp,softmax
from shared import ROOT,LAWS,BANDS,PERIODS,SITES,TEST,FRAC,RES,N,rows,save,jobs,file_for
from sample import quant

def put(values,key):
    return np.array([float(r[key])for r in values])

def mixture(group):
    # Average repeated estimates within each band before applying the period prior.
    # A deletion changes a replicate count, not the relative prior on the bands.
    n={b:sum(r["band"]==b for r in group)for b in BANDS}
    return softmax(np.array([float(v["logW"])+math.log(FRAC[v["band"]]/n[v["band"]])for v in group]))

def precision(y):
    return math.sqrt(sum((len(a)-1)*np.var(a)for a in y))

def geometry():
    orig=list(jobs());by={}
    for job in orig:
        with np.load(file_for(job,"geometry"))as a:
            by[job["seed"]]={k:a[k]for k in a.files}
    out=[]
    for law,band,host,period in product(LAWS,BANDS+("combined",),SITES,PERIODS):
        group=[v for v in orig if law==v["law"] and band in ("combined",v["band"])]
        prior=mixture(group)
        masses=[];sep=[];angular=[];edge_on=[];weights=[];eligible=[];qa=[];geom=[]
        for f,job in zip(prior,group):
            a=by[job["seed"]]
            mass=a["mass"+str(host)]
            light=a["light2"] if host==2 else 1.-a["light2"]
            radius=np.cbrt(mass/1047.35*(period/365.25)**2)
            ok=(radius<=.10*a["pericenter"])&(mass>=11.)
            assert np.array_equal(ok,a[f"s{host}p{period}"])
            masses.extend(mass);sep.extend(a["pericenter"])
            angular.extend(radius*light*a["plx"]/mass)
            # Intrinsic speed of the luminous host around the satellite subsystem barycenter.
            edge_on.extend(2.*math.pi*149597870700.*radius/(mass*period*86400.))
            weights.extend(f*a["w"]);eligible.extend(ok)
            qa.extend(mass>=11.);geom.extend(radius<=.10*a["pericenter"])
        w=np.asarray(weights);select=np.asarray(eligible)
        assert abs(w.sum()-1.)<1.e-8
        score=w@select
        a=np.asarray(angular)
        def vals(data):
            if not select.any():return [""]*3
            return quant(np.asarray(data),w*select,[.05,.50,.95])
        out.append(dict(law=law,band=band,host=host,days=period,eligible=score,p_mass=w@np.asarray(qa),
            p_separation=w@np.asarray(geom),n_states=len(w),n_pass=int(sum(select)),all_mas_median=quant(a,w,[.5])[0],
            **{v+"_"+k:x for v,q in (("mas",a),("host_mass",masses),("pericenter",sep),("edge_on_ms",edge_on))for k,x in zip(("q05","q50","q95"),vals(q))}))
    assert len(out)==60
    return out

def parent_support(v,weights):
    a=np.bincount(np.asarray([int(x["parent"])for x in v]),weights=weights)
    assert abs(a.sum()-1.)<1.e-8
    return 1./(a@a),max(a)

def groups():
    candidates=rows("eligibility")
    data=defaultdict(list)
    for v in rows("trials"):
        data[int(v["seed"]),int(v["host"]),int(v["days"])].append(v)
    used={};diag=[]
    for r in candidates:
        sid=int(r["seed"]);h=int(r["host"]);k=int(r["days"])
        if k not in TEST:continue
        vals=data[sid,h,k]
        assert len(vals)==N*int(float(r["prob"])>0.)
        if not vals:raise ValueError("An empty trial stratum needs a reported failure")
        assert [int(v["trial"])for v in vals]==list(range(N))
        gain=put(vals,"log_ratio")
        z=logsumexp(gain)-math.log(N)
        base=parent_support(vals,np.ones(N)/N)
        test=parent_support(vals,softmax(gain))
        quality=int(min(base[0],test[0])>=N/2 and max(base[1],test[1])<.2 and r["support"]=="1")
        diag.append(dict(**r,trials=N,initial_n=base[0],initial_peak=base[1],final_n=test[0],final_peak=test[1],
            log_ratio=z,mean_power=put(vals,"power").mean(),trial_support=quality))
        used[sid,h,k]=vals
    return used,diag

def value(group,store,mode=0,which=0):
    law=group[0]["law"];h=int(group[0]["host"]);days=int(group[0]["days"])
    frac=put(group,"prob")
    raw=mixture(group)
    eligible=raw@frac
    assert 0.<eligible<=1.+1.e-10
    weights=raw*frac/eligible
    combined=[];wt=[]
    for x,g in zip(weights,group):
        seq=store[int(g["seed"]),h,days]
        if mode:seq=[r for r in seq if int(r["trial"])%mode!=which]
        wt.extend([x/len(seq)]*len(seq))
        combined.extend(seq)
    w=np.asarray(wt)
    assert abs(w.sum()-1.)<1.e-9
    dl=put(combined,"log_ratio")
    p=put(combined,"power")
    estimates=dict(log_ratio=logsumexp(dl,b=w),power=w@p,eligible=eligible)
    return estimates,combined,w

def contrasts(geom):
    data,stats=groups()
    out=[];droprows=[]
    for law,band,host,k in product(LAWS,BANDS+("combined",),SITES,TEST):
        tag=dict(law=law,band=band,host=host,days=k)
        g=[r for r in stats if r["law"]==law and band in ("combined",r["band"])and int(r["days"])==k and int(r["host"])==host]
        assert len(g)==(8 if band=="combined"else 4)
        nominal,items,w=value(g,data)
        prior=next(r for r in geom if all(r[col]==v for col,v in tag.items()))
        assert abs(nominal["eligible"]-prior["eligible"])<1.e-9
        variations=defaultdict(list)
        for v in g:
            partial=value([a for a in g if a["seed"]!=v["seed"]],data)[0]
            variations[v["band"]].append(partial)
            droprows.append(dict(**tag,removed_band=v["band"],seed=v["seed"],**partial))
        subsets=[value(g,data,4,i)[0]for i in range(4)]
        halves=[value(g,data,2,i)[0]for i in (0,1)]
        errors={}
        for attr in ("log_ratio","power","eligible"):
            errors[attr+"_scale"]=precision([put(a,attr)for a in variations.values()])
            errors[attr+"_interleaved"]=precision([put(subsets,attr)])
            errors[attr+"_half_gap"]=abs(halves[1][attr]-halves[0][attr])
        span=max(np.ptp(put([x for x in g if x["band"]==b],"log_ratio"))for b in variations)
        ok=int(all(r["trial_support"] for r in g)and span<1.)
        q={}
        for col in ("d","d_gaia","d_field","d_rv","max_gaia_mas","max_field_mas","max_host_ms","log_ratio","power","power_gaia","best_cell_power","worst_cell_power"):
            vals=put(items,col)
            for label,number in zip(("q05","q50","q95"),quant(vals,w,[.05,.5,.95])):
                q[col+"_"+label]=number
            q[col+"_max"]=max(vals)
        cap=put(items,"max_kinetic_ratio")
        out.append(dict(**tag,n=len(items),support=ok,**nominal,**errors,span=span,
            power_gaia=w@put(items,"power_gaia"),eligible_n=min(put(g,"effective")),
            trial_n=min(put(g,"final_n")),trial_peak=max(put(g,"final_peak")),
            max_e=max(put(items,"max_eccentricity")),max_kinetic=max(cap),n_unbound=int(np.sum(cap>=1.)),**q))
    assert len(stats)==64 and len(out)==24 and len(droprows)==128
    save("run_checks",stats);save("comparison",out);save("deletions",droprows)
    for v in out:
        if v["band"]=="combined":print(v["law"],v["host"],v["days"],v["support"],*(round(v[k],6)for k in ("eligible","log_ratio","log_ratio_scale","log_ratio_interleaved","power","d_q50","d_q95")))

if __name__=="__main__":
    geo=geometry()
    save("geometry",geo)
    contrasts(geo)
