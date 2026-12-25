"""Check sensitivity to host masses and the satellite-to-host mass ratio.

The experiment uses the same data, grid and draws as the nominal 93-source
search. Recompute the null maxima for every distinct ceiling. Never choose
the smallest tail probability without accounting for these alternatives.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from combined import merged
from family import paired
from literature import model_links
from physical import cap_trials, capmax, clipped, coefficients
from search import dark_mass, reflex, score
from survey import NOISE, SEED, draw, model

J2126 = "6348511080000131072"


def options(host,alternative,method):
    """Host and dark secondary at each ceiling, in Jupiter masses."""
    return [
        ("adopted",host,min(13.,.30*host),"survey"),
        ("alternative",alternative,min(13.,.30*alternative),method),
        ("envelope",13./.30,13.,"maximum possible axis"),
        ("ten percent",host,.10*host,"survey"),
        ("one percent",host,.01*host,"survey"),
    ]


def trial_matrix(s,inv,limits,noise,chunk=96):
    """Project once per frequency and simulation, then vary the mass limit."""
    z=s.resid(noise)
    bank=s.bank.reshape(-1,len(s.t))
    peak=np.empty((len(limits),z.shape[1]))
    for i in range(0,z.shape[1],chunk):
        sel=slice(i,i+chunk)
        projection=bank@np.ascontiguousarray(z[:,sel],dtype=np.float32)
        pv=projection.reshape(len(s.freq),4,-1)
        for j,limit in enumerate(limits):
            peak[j,sel]=capmax(pv,inv,limit)[0]
    return score(peak/np.sum(z*z,axis=0),s.df0)


def trials(root,s,sid,group,n,limits):
    key=hashlib.sha256()
    for f in ("mass_scenarios.py","physical.py","epochs.py","search.py","survey.py"):
        key.update(Path(__file__).with_name(f).read_bytes())
    for v in ([SEED,n,group[0],group[2]],group[1],s.t,s.freq,s.sigma,s.x,s.data.y,limits):
        key.update(np.ascontiguousarray(v).tobytes())
    cache=root/"scenarios"
    cache.mkdir(exist_ok=True)
    path=cache/(sid+"-"+key.hexdigest()[:16]+".npz")
    if path.exists():
        with np.load(path,allow_pickle=False) as saved:
            return {k:saved[k] for k in NOISE}
    unique,ix=np.unique(np.ascontiguousarray(limits),axis=0,return_inverse=True)
    inv=coefficients(s)
    nominal=cap_trials(s,sid,group,limits[0],inv,n,root/"capped")
    result={}
    for k in NOISE:
        simulated=trial_matrix(s,inv,unique,draw(s,sid,group,k,n))
        maxima=simulated[ix.ravel()]
        np.testing.assert_allclose(maxima[0],nominal[k],rtol=1.e-7,atol=1.e-9)
        if np.any(np.diff(maxima[[4,3,0,2]],axis=0)<-1.e-8):
            raise ArithmeticError("Larger cap produced a smaller maximum")
        result[k]=maxima
    np.savez(path,**result)
    return result


def process(root,out,main,samples,shared,offline,n):
    link=model_links(root,main)
    valid=link[link.mass_evo.notna() & ~link.unresolved_multiple]
    alt=valid.set_index("source_id",verify_integrity=True).mass_evo.to_dict()
    alt[J2126]=13.30  # Midpoint of 11.6–15 from Deacon et al. (2016).
    data=[]
    matrices={k:[] for k in NOISE}
    for tag,meta,series,groups in merged(root,main,samples,shared,offline):
        for t in meta.sort_values("source_id").itertuples():
            sid=t.source_id
            h=t.mass_for_sim_mj
            if sid not in series or not np.isfinite(h):
                continue
            s=model(series[sid])
            note=("Deacon et al. 2016" if sid==J2126 else "UCS model") if sid in alt else "survey"
            configs=options(h,alt.get(sid,h),note)
            limits=np.stack([reflex(s.period,moon,host,t.parallax_mas) for key,host,moon,_ in configs])
            sims=trials(root,s,sid,groups[sid],n,limits)
            for k in NOISE:
                matrices[k].append(sims[k])
            for (key,host,moon,basis),mx in zip(configs,limits):
                gain=clipped(s.gain,s.alpha,mx)
                j=gain.argmax()
                size=min(mx[j],s.alpha[j])
                data.append(dict(source_id=sid,name=t.name,sample=tag,scenario=key,
                    mass_rule=basis,host_mj=host,cap_mj=moon,q_cap=moon/host,
                    grid_day=s.period[j],score=score(gain[j]/s.chi,s.df0),axis_mas=size,
                    free_mas=s.alpha[j],at_cap=s.alpha[j]>=mx[j],
                    dark_mj=dark_mass(s.period[j],size,host,t.parallax_mas),n_null=n))
            print("Mass assumptions",len(data)//len(configs),t.name,flush=True)
    tbl=pd.DataFrame(data)
    for law in NOISE:
        null=np.vstack(matrices[law])
        _,adjusted,_=paired(tbl.score.to_numpy(),null)
        tbl[law+"_rank_pool"]=adjusted
        for label,group in tbl.groupby("scenario"):
            p,ranks,raw=paired(group.score.to_numpy(),null[group.index])
            tbl.loc[group.index,law+"_source"]=p
            tbl.loc[group.index,law+"_rank_all"]=ranks
            tbl.loc[group.index,law+"_all"]=raw
    tbl.to_csv(out/"mass_scenarios.csv",index=False,float_format="%.10g")
