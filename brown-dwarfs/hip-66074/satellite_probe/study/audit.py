"""Independent standard-library checks of the compact-satellite tables."""
from collections import defaultdict,Counter
from itertools import product
import csv,math,statistics
from shared import ROOT,TABLE,REF,LAWS,BANDS,SITES,TEST,PERIODS,N,read,rows,check,jobs
NROWS={"eligibility":160,"geometry":60,"trials":2048,"precision":16,
       "run_checks":64,"comparison":24,"deletions":128,"independent":16,"validation":64}

def close(x,y,tol=1.e-10):
    assert math.isclose(float(x),float(y),rel_tol=tol,abs_tol=tol),(x,y)
def count(x,k):return int(x[k])
def v(x,k):return float(x[k])
def column(a,k):return [v(x,k)for x in a]
def ident(r):return r["law"],r["band"],count(r,"host"),count(r,"days")
def tag(r):return count(r,"seed"),count(r,"host"),count(r,"days")
def allkeys(a,fun):
    d={fun(x):x for x in a}
    assert len(d)==len(a)
    return d
def numbers():
    out={k:rows(k)for k in NROWS}
    for k,n in NROWS.items():
        assert len(out[k])==n,(k,n)
        for x in out[k]:
            for field,s in x.items():
                if field in ("law","band","name","removed_band"):continue
                if not s:
                    assert (k=="geometry" and count(x,"n_pass")==0 and "_q"in field)or(k=="eligibility"and field=="median_mas"and v(x,"prob")==0.)
                else:assert math.isfinite(float(s))
    return out
def mixture(a):
    # Equal weight for the replicate estimates in a period band.
    counts=Counter(b["band"]for b in a)
    top=max(column(a,"logW"))
    scale={"short":math.log(2000/500),"long":math.log(7000/2000)}
    raw=[math.exp(v(b,"logW")-top)*scale[b["band"]]/counts[b["band"]]for b in a]
    return [z/sum(raw)for z in raw]
def efficiency(rows,w):
    parents=defaultdict(float)
    for t,f in zip(rows,w):parents[count(t,"parent")]+=f/sum(w)
    return 1./sum(x**2 for x in parents.values()),max(parents.values())
def avg(a,w):return math.fsum(x*y for x,y in zip(a,w))/math.fsum(w)
def quantile(series,w,p):
    pairs=sorted(zip(series,w),key=lambda z:z[0])
    total=sum(w);cum=0.
    for val,q in pairs:
        current=(cum+q/2)/total
        if current>=p:
            if cum==0.:return val
            return prev+(val-prev)*(p-mid)/(current-mid)
        prev,mid=val,current
        cum+=q
    return pairs[-1][0]
def estimates(group,trials,npart=0,omit=0):
    raw=mixture(group)
    mass=[p*v(r,"prob")for p,r in zip(raw,group)]
    a=[];w=[]
    for row,f in zip(group,mass):
        block=[r for r in trials[tag(row)]if not npart or int(r["trial"])%npart!=omit]
        a.extend(block);w.extend([f/len(block)]*len(block))
    ratio=avg([math.exp(v(t,"log_ratio"))for t in a],w)
    return dict(eligible=sum(mass),log_ratio=math.log(ratio),power=avg(column(a,"power"),w)),a,w
def scale(a):
    m=sum(a)/len(a)
    return (1.-1./len(a))*math.fsum((x-m)**2 for x in a)
def cells(group,g):
    result=[]
    for b in BANDS:
        y=[x for x in group if x["band"]==b]
        if y:
            assert len(y)==4
            result.append(max(column(y,"log_ratio"))-min(column(y,"log_ratio")))
    close(g["span"],max(result))
    assert int(all(int(a["trial_support"])for a in group)and max(result)<1.)==count(g,"support")

def main():
    check()
    data=numbers()
    jobs_by_seed={a["seed"]:a for a in jobs()}
    seeds=list(jobs_by_seed)
    E=allkeys(data["eligibility"],tag)
    A=allkeys(data["geometry"],ident)
    V=allkeys(data["validation"],tag)
    D=allkeys(data["run_checks"],tag)
    R=allkeys(data["comparison"],ident)
    deltas=allkeys(data["deletions"],lambda x:ident(x)+(int(x["seed"]),))
    assert set(E)==set(product(seeds,SITES,PERIODS))
    assert set(D)==set(V)==set(product(seeds,SITES,TEST))
    assert set(A)==set(product(LAWS,BANDS+("combined",),SITES,PERIODS))
    assert set(R)==set(product(LAWS,BANDS+("combined",),SITES,TEST))
    for (seed,h,k),e in E.items():
        for key,x in jobs_by_seed[seed].items():assert str(x)==e[key],key
        assert 0.<=v(e,"prob")<=1.+1.e-8 and 0<=count(e,"eligible")<=count(e,"count")
        assert int(v(e,"prob")>0. and v(e,"effective")>=100. and v(e,"peak")<.05)==count(e,"support")
        if k in TEST:assert count(e,"eligible")>0
    for (law,band,h,k),r in A.items():
        g=[a for a in E.values()if a["law"]==law and band in("combined",a["band"])and tag(a)[1:]==(h,k)]
        close(r["eligible"],avg(column(g,"prob"),mixture(g)))
        assert count(r,"n_states")==sum(column(g,"count"))and count(r,"n_pass")==sum(column(g,"eligible"))
        assert 0.<=v(r,"eligible")<=min(v(r,"p_mass"),v(r,"p_separation"))+1.e-10
        assert v(r,"all_mas_median")>0.
        if count(r,"n_pass"):
            for field in ("mas","edge_on_ms","host_mass","pericenter"):
                assert 0.<v(r,field+"_q05")<=v(r,field+"_q50")<=v(r,field+"_q95")
            # Transform the conditional host-mass median to speed. Interpolation
            # of a monotone function on a discrete sample need not commute exactly.
            mass=v(r,"host_mass_q50")
            aa=(mass/1047.35*(k/365.25)**2)**(1/3)
            speed=2.*math.pi*aa*149597870700./(86400.*k*mass)
            close(r["edge_on_ms_q50"],speed,.01)
    for (seed,h,k),d in V.items():
        assert d["law"]==E[seed,h,k]["law"]and d["band"]==E[seed,h,k]["band"]
        assert 0.<v(d,"families")and 0.<v(d,"trial_families")<=N+1.e-8
        assert 1<=int(d["distinct_trials"])<=N
        assert max(v(d,"delta_"+x)for x in ("ln","power","d"))<1.e-8
    assert {int(r["seed"])for r in data["precision"]}==set(seeds)
    for p in data["precision"]:
        assert 4<=count(p,"n_checked")<=12 and count(p,"n_zero")==4
        for k in ("base","five","zero"):
            assert v(p,k+"_sky_mas")<.001 and v(p,k+"_rv_ms")<.01
        assert max(v(p,c)for c in ("momentum","center","mass"))<1.e-9
        assert max(v(p,c)for c in ("base_absln","compiled_absln"))<2.e-7
        assert max(v(p,c)for c in ("zero_absln","tight_absln","tight_abs_power"))<.01
    assert set(allkeys(data["independent"],tag))==set(product(seeds[:4],SITES,TEST))
    for p in data["independent"]:
        assert int(p["trial"])==0 and v(p,"sky_mas")<.001 and v(p,"rv_ms")<.05 and 16.<v(p,"span_yr")<17.
    T=defaultdict(list)
    for t in data["trials"]:
        i=tag(t);g=E[i]
        assert [g[k]for k in ("law","band","name")]==[t[k]for k in ("law","band","name")]
        assert 0<=count(t,"pick")<count(g,"count")
        assert int(t["original_row"])//2==int(t["parent"])
        assert int(t["events"])==492 and 0.<v(t,"a_au")and 0.<v(t,"min_radius")<=1.<=v(t,"max_radius")
        assert v(t,"max_kinetic_ratio")>=.5 and v(t,"max_eccentricity")>=0.
        assert v(t,"max_radius_over_separation")>0.
        close(v(t,"d")**2,math.fsum(v(t,"d_"+k)**2 for k in ("gaia","field","rv")))
        assert .01-1.e-12<=v(t,"power_gaia")<=v(t,"power")+1.e-12
        assert .01-1.e-12<=v(t,"worst_cell_power")<=v(t,"power")+1.e-12<=v(t,"best_cell_power")+2.e-12<=1.+3.e-12
        T[i].append(t)
    assert set(T)==set(D)
    for i,u in D.items():
        assert all(u[k]==value for k,value in E[i].items())
        a=T[i]
        assert count(u,"trials")==N and [count(t,"trial")for t in a]==list(range(N))
        gains=[math.exp(v(t,"log_ratio"))for t in a]
        ok=int(u["support"])
        for label,w in (("initial",[1.]*N),("final",gains)):
            n,top=efficiency(a,w)
            close(n,u[label+"_n"]);close(top,u[label+"_peak"])
            ok*=int(n>=N/2 and top<.2)
        close(math.log(sum(gains)/N),u["log_ratio"])
        close(statistics.mean(column(a,"power")),u["mean_power"])
        assert ok==count(u,"trial_support")
    for key,result in R.items():
        law,band,h,k=key
        g=[r for r in D.values()if r["law"]==law and band in ("combined",r["band"])and tag(r)[1:]==(h,k)]
        cells(g,result)
        estimate,a,w=estimates(g,T)
        close(result["eligible"],A[key]["eligible"])
        assert len(a)==int(result["n"])and len(a)in (128,256)
        close(result["power_gaia"],avg(column(a,"power_gaia"),w))
        close(result["trial_n"],min(column(g,"final_n")))
        close(result["eligible_n"],min(column(g,"effective")))
        close(result["trial_peak"],max(column(g,"final_peak")))
        close(result["max_kinetic"],max(column(a,"max_kinetic_ratio")))
        close(result["max_e"],max(column(a,"max_eccentricity")))
        assert int(result["n_unbound"])==sum(x>=1. for x in column(a,"max_kinetic_ratio"))
        for k1 in ("d","d_gaia","d_field","d_rv","max_gaia_mas","max_field_mas","max_host_ms","log_ratio","power","power_gaia","best_cell_power","worst_cell_power"):
            vals=column(a,k1)
            close(max(vals),result[k1+"_max"])
            for p in (5,50,95):close(quantile(vals,w,p/100.),result[k1+f"_q{p:02d}"])
        drops=defaultdict(list)
        for item in g:
            s=tag(item)[0];r=deltas[key+(s,)]
            assert r["removed_band"]==item["band"]
            drop=estimates([z for z in g if tag(z)[0]!=s],T)[0]
            drops[r["removed_band"]].append(drop)
            for name,u in drop.items():close(u,r[name])
        alternates={q:[estimates(g,T,q,j)[0]for j in range(q)]for q in (2,4)}
        for name,u in estimate.items():
            close(u,result[name])
            close(math.sqrt(sum(scale(column(s,name))for s in drops.values())),result[name+"_scale"])
            close(math.sqrt(scale(column(alternates[4],name))),result[name+"_interleaved"])
            close(abs(alternates[2][0][name]-alternates[2][1][name]),result[name+"_half_gap"])
    print("Verified",len(E),"geometries by run,",len(A),"pooled geometries,",len(D),"trial groups,",
          len(R),"comparisons,",len(deltas),"deletions,",len(data["trials"]),"complete hypotheses,",
          sum(count(x,"support")for x in R.values()),"supported.")
if __name__=="__main__":main()
