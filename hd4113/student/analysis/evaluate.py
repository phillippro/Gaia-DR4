"""Posterior predictions, internal residuals and calibration sensitivities."""
import csv
import numpy as np
from projection import (ROOT, DATA, folder, FITS, inputs, load_draws, polar, read,
                    relative, sky_quantiles, QUANTILES, FORECAST, wrapped)
from checks import gravity
from forecast import distinguish

OUT=ROOT/"results"


def discrepancy(pred,values,V):
    """Descriptive quadratic distance with cross-epoch prediction covariance."""
    pred=pred.reshape(len(pred),-1)
    delta=np.ravel(values)-pred.mean(axis=0)
    total=np.cov(pred.T)+V
    return dict(D2=float(delta@np.linalg.solve(total,delta)),dimensions=int(len(delta)),
                residual_mas=delta.tolist(),total_cov_mas2=total.tolist())


def polar_errors(en,V):
    """First-order propagation in radius (mas) and PA (deg)."""
    east,north=en
    r=np.hypot(east,north)
    J=np.array([[east/r,north/r],[north/r**2*180/np.pi,-east/r**2*180/np.pi]])
    return np.sqrt(np.diag(J@V@J.T))


def compare_w(d):
    result={}
    for k,j in [("H",0),("L",1)]:
        sky=inputs(k)
        # Use the epoch convention of the relevant reduction.
        times=sky["days"][:-2]
        measured=np.array(sky["xy"][:-2])
        cov=np.array(sky["image_cov"])[:-4,:-4]
        pred=relative(d,times)
        y=measured[j]
        V=cov[2*j:2*j+2,2*j:2*j+2]
        r,p=polar(y)
        sr,sp=polar_errors(y,V)
        pos=pred[:,j]
        model_pa=polar(pos)[1]
        residual=wrapped(p-model_pa)
        result[k]=dict(all_sphere=discrepancy(pred,measured,cov),
                       july2016=discrepancy(pos,y,V),julian_date=times[j],
                       predicted=sky_quantiles(pos),
                       observed=dict(rho_mas=float(r),pa_deg=float(p),sigma_rho_mas=float(sr),
                                     sigma_pa_deg=float(sp)),
                       pa_residual_deg=float(residual.mean()),
                       pa_combined_sd_deg=float(np.hypot(residual.std(ddof=1),sp)),
                       pa_standardized=float(residual.mean()/np.hypot(residual.std(ddof=1),sp)))
    result["separation_of_reductions_mas"]=float(np.linalg.norm(
        np.array(inputs("H")["xy"][0])-inputs("L")["xy"][1]))
    return result


def gravity_check(d):
    # GRAVITY enters every fit. A common positional floor cancels in the difference.
    g=inputs("W")
    obs=np.array(g["xy"])
    pred=relative(d,g["days"])
    contrast=np.hstack([-np.eye(2),np.eye(2)])
    obs_delta=obs[1]-obs[0]
    delta=pred[:,1]-pred[:,0]
    V=gravity()
    record=dict(observed_delta_mas=obs_delta.tolist(),
                predicted_delta_mas=np.median(delta,axis=0).tolist(),
                assumed_delta_sd_mas=np.sqrt(np.diag(contrast@V@contrast.T)).tolist(),
                formal_delta_sd_mas=np.sqrt(np.diag(contrast@gravity(0,0)@contrast.T)).tolist())
    # Reweight joint draws (including parallax) by the replacement Gaussian
    # likelihood. Both determinants cancel in normalized weights at fixed V.
    residual=(pred-obs).reshape(-1,4)
    tests={}
    for test,alt in [("formal",gravity(0.,0.)),("baseline",V),("independent_0p15",gravity(.15,.10))]:
        B=np.linalg.inv(alt)-np.linalg.inv(V)
        ll=-.5*np.einsum("ij,ij->i",residual@B,residual)
        w=np.exp(ll-ll.max())
        w/=w.sum()
        order=np.argsort(d["i_C"])
        iq=np.interp(QUANTILES,np.cumsum(w[order])-.5*w[order],d["i_C"][order])
        tests[test]=dict(weight_count=float(1/(w@w)),max_weight=float(w.max()),
                         i_C_deg=iq.tolist(),P_i_C_lt90=float(w@(d["i_C"]<90)),
                         P_mutual_gt90=float(w@(d["mutual"]>90)))
    record["reweight"]=tests
    return record


def summarize(cases=FITS):
    OUT.mkdir(exist_ok=True)
    draws={k:load_draws(k) for k in cases}
    epochs=[("2016-07-20 H2",inputs("H")["days"][0])]
    with (DATA/"sphere.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["use"]=="validation":
                epochs.append((r["utc"]+" "+r["band"],float(r["mjd_utc"])+2400000.5))
    epochs.extend(list(zip(inputs("H")["labels"][1:],inputs("H")["days"][1:])))
    epochs.append(("2027-08-15 07:50 UTC",FORECAST))
    result={"comparison":compare_w(draws["W"]),"fits":{}}
    future={}
    with (OUT/"predictions.tsv").open("w",newline="") as pf, (OUT/"posteriors.tsv").open("w",newline="") as sf:
        pa=csv.writer(pf, delimiter="\t", lineterminator="\n")
        st=csv.writer(sf, delimiter="\t", lineterminator="\n")
        qnames=["p025","p16","p50","p84","p975"]
        pa.writerow(["case","epoch","jd","quantity"]+qnames)
        st.writerow(["case","quantity"]+qnames+["rhat","bulk_ess","tail_ess"])
        for k,d in draws.items():
            report=read(folder(k)/"summary.json")
            diag=report["diagnostics"]
            for key,v in diag.items():
                st.writerow([k,key]+v["q"]+[v["rhat"],v["bulk"],v["tail"]])
            pred=relative(d,[t for _,t in epochs])
            for j,(name,t) in enumerate(epochs):
                for key,qs in sky_quantiles(pred[:,j]).items():
                    pa.writerow([k,name,t,key]+qs)
            future[k]=pred[:,-1]
            m=inputs(k)
            i16=1 if k=="L" else 0
            if k!="W":
                idx=slice(2*i16,2*i16+2)
                y=np.array(m["xy"][i16])
                C=np.array(m["image_cov"])[idx,idx]
                v=relative(d,m["days"][i16])[:,0]
                signal=dict(data_mas=y.tolist(),predicted=sky_quantiles(v),
                            residual_mas=(y-np.median(v,axis=0)).tolist(),
                            angle_residual_deg=float(wrapped(polar(y)[1]-np.median(polar(v)[1]))),
                            angle_measurement_sd_deg=float(polar_errors(y,C)[1]))
            else:
                signal=None
            info=dict(max_rhat=max(v["rhat"] for v in diag.values()),
                      min_bulk=min(v["bulk"] for v in diag.values()),
                      min_tail=min(v["tail"] for v in diag.values()))
            result["fits"][k]=dict(stats=info,probability=report["probabilities"],
                                    july2016_in_sample=signal,gravity=gravity_check(d),
                                    forecast=sky_quantiles(future[k]))
    result["forecast_design"]=distinguish(future)
    result["forecast_jd_tdb"]=FORECAST
    return result


if __name__=="__main__":
    import json
    print(json.dumps(summarize(),indent=2,allow_nan=False))
