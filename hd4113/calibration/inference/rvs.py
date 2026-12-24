"""Gaia DR4 epoch spectroscopy as a held-out diagnostic only."""
import csv
import hashlib
import json
import numpy as np
from astropy.table import Table
from scipy.special import logsumexp
from predictions import OUTPUT, read, q, table, Time, orbit, take

SOURCES={'A':5000774703569900800, 'B':5000774909728716544}


def load(which):
    path=OUTPUT/f'rvs_{which}.xml'
    rows=Table.read(path,format='votable')
    sid=SOURCES[which]
    assert (rows['source_id']==sid).all()
    assert b'timeorigin="2455197.5" timescale="TCB"' in path.read_bytes()
    valid=np.asarray(rows['rv_validity_flag'],dtype=bool)
    print(which,len(rows),valid.sum(),np.ma.median(rows['radial_velocity'][valid]),flush=True)
    use=rows[valid]
    t=Time(2455197.5,np.asarray(use['obs_time_rv']),format='jd',scale='tcb').tdb.jd
    assert np.all((t>2456800)&(t<2459000))
    y=1000.*np.ma.filled(use['radial_velocity'].astype(float),np.nan)
    s=1000.*np.ma.filled(use['radial_velocity_error'].astype(float),np.nan)
    assert np.isfinite(y+s).all() and min(s)>0.
    assert len(np.unique(use['transit_id']))==len(use)
    source=next(r for r in csv.DictReader((OUTPUT/'pair_dr4_rvs.csv').open()) if int(r['source_id'])==sid)
    origin='https://gea.esac.esa.int/data-server/data?ID='+str(sid)+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA'
    meta=dict(source_id=sid,archive=origin,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        n_all=len(rows),n_valid=len(y),n_combined=int(source['rv_nb_transits']),
        multi_kms=float(source['radial_velocity_single']),multi_error_kms=float(source['radial_velocity_single_error']),
        median_err_mps=np.median(s),median_rv_mps=np.median(y),range_date=q(t),
        weighted_rv=np.average(y,weights=s**-2),chi_flat=np.sum(((y-np.average(y,weights=s**-2))/s)**2))
    return t,y,s,[str(v) for v in use['transit_id']],meta


def run():
    d=read('extended')
    result={}
    out=[]
    for label in ('A','B'):
        t,y,s,ids,meta=load(label)
        result[label]=meta
        if label=='A':
            b=orbit(d,'b',t)[1]
            c=orbit(d,'C',t)[1]
            r=y-b-c
            off=np.average(r,axis=1,weights=s**-2)
            chi=np.sum(((r-off[:,None])/s)**2,axis=1)
            contrast=(meta['chi_flat']-chi)/2.
            w=np.exp(contrast-logsumexp(contrast))
            meta.update(offset_mps=q(off),chi_orbit=q(chi),log_ratio_orbit_to_constant=logsumexp(contrast)-np.log(len(chi)),
                        weight_ess=1/(w@w),delta_chi2=q(meta['chi_flat']-chi),
                        span_predicted_mps=q(np.ptp(b+c,axis=1)))
            model=np.median(b+c+off[:,None],axis=0)
        else:
            model=np.full(len(y),meta['weighted_rv'])
        for j in np.argsort(t):
            out.append(dict(component=label,source_id=SOURCES[label],transit_id=ids[j],BJD_TDB=t[j],rv_mps=y[j],
                    sigma_mps=s[j],model_mps=model[j],residual_mps=y[j]-model[j]))
        print(label,meta,flush=True)
    result['difference_B_minus_A_kms']=result['B']['multi_kms']-result['A']['multi_kms']
    result['formal_difference_error_kms']=np.hypot(result['B']['multi_error_kms'],result['A']['multi_error_kms'])
    table(OUTPUT/'rvs_heldout.csv',out)
    (OUTPUT/'rvs_heldout.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run()
