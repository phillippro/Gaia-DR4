"""Uniform candidate audit and real-epoch recovery. Keep IDs as 64-bit integers.
Run python details.py --fits fits --results results --draws 100000.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import beta
from astropy.time import Time
from stellar_epoch import (read_product,extract,baseline,matrix,score,calibrate,PRODUCTS)
from scan_check import evaluate

TDI=0.0009828

def photo(row,tab,folder):
    """For ungated/8-gated nominal chords also sum actual image samples."""
    tid=int(tab.transit.iloc[0])
    im=read_product(folder/f"{row.star}_EPOCH_IMAGE.fits",row.star)[tid]
    pos=0
    data=[]
    q=tab.copy()
    q['number_mp']=int(row.number_mp)
    q['tdelta']=q.tcb_s-row.t0*86400
    q['delta']=q.tdelta-row.tca_offset_s
    q['E']=q.gate.map({0:TDI*4494,8:TDI*256})
    q['overlap_s']=(np.minimum(q.delta+q.E/2,row.nominal_chord_s/2)-np.maximum(q.delta-q.E/2,-row.nominal_chord_s/2)).clip(lower=0.)
    for a in q.itertuples():
        k=int(a.af)
        u,v=int(im['n_samp_al'][k]),int(im['n_samp_ac'][k])
        raw=np.array(im['af19_samples'][pos:pos+u*v],float).reshape((u,v))
        pos+=u*v
        mult=12 if v==1 else 2 if k==1 else 1
        rate=raw/a.E-im['background'][k]*mult
        total=rate.sum()
        q.loc[q.af==k,'window_rate']=total
        for al,line in enumerate(rate):
            data.append(dict(star=row.star,transit=tid,af=k,al=al,rate=float(sum(line)),
                             **{f'ac{i}':x for i,x in enumerate(line)}))
    assert pos==len(im['af19_samples'])
    return q,pd.DataFrame(data)

def audit(inputs,ext,folder,result,draws):
    events=[]; exposures=[];windows=[]; raw=[]; eligible=[]
    seen=set()
    for r in inputs.itertuples():
        assert r.star not in seen
        seen.add(r.star)
        # Read available products separately; no time coverage is assigned to missing files.
        z,stats=extract(int(r.star),folder)
        row=dict(star=r.star,route=r.route,number_mp=r.number_mp,t0=r.t0,tc=r.tc,
                 shift_mas=r.shift_mas,pm_ok=r.pm_ok,sso_transit=r.transit_id,**{k:v for k,v in stats.items() if k!='star'})
        row.update(status='incomplete',nearby=0,shared=False,gate_ok=False,testable=False)
        if not z.empty:
            z=baseline(z)
            z['route']=r.route
            z['shift_mas']=r.shift_mas
            z['reported_target']=abs(z.tcb_s-r.t0*86400)<=60
            if stats['joint']>0:
                eligible.append(z)
        if min(stats[x] for x in ('ast','phot','image'))>0:
            row['status']='no_joint_epoch'
            tid=z.loc[(abs(z.tcb_s-r.t0*86400)<=60)&z.joint,'transit'].unique()
            row['nearby']=len(tid)
            row['nearest_ast_dt_s']=min(abs(z.tcb_s-r.t0*86400).dropna(),default=np.nan)
            if len(tid)==1:
                q=z[z.transit==tid[0]].copy()
                q['time_s']=q.tcb_s-r.t0*86400
                exposures.append(q)
                oth=z[z.transit!=tid[0]]
                ref=oth[oth.usable].flux.median()
                row.update(stellar_transit=str(int(tid[0])),shared=str(int(tid[0]))==str(r.transit_id),
                           gate_ok=bool((q.gate==0).all()),ungated_valid=q.usable.sum(),ref_flux=ref,
                           other_n=oth[oth.usable].transit.nunique(),multi=bool(q.multi.any()),blended=bool(q.blended.any()),
                           status='insufficient_quality')
                if r.route=='A':
                    row.update(evaluate(z,r._asdict()))
                if r.route!='control':
                    x=ext.loc[ext.star==r.star].iloc[0]
                    if x.nominal_chord_s>0:
                        zc,px=photo(x,q,folder)
                        zc['ref_flux']=ref
                        zc['nominal_snr']=zc.overlap_s/zc.E*ref/zc.flux_err
                        windows.append(zc);raw.append(px)
                # Identical 3 s coincidence screen, not an event-duration estimate.
                d=matrix(q)
                if len(d['star']):
                    row['status']='outside_good_exposure'
                    for suffix,delta in [('',0.),('_early',-12.),('_late',12.)]:
                        tc=r.t0*86400+r.tc+delta
                        on=q.usable & (abs(q.tcb_s-tc)<(4494*TDI+3.)/2)
                        row['testable'+suffix]=bool(on.any())
                        if not on.any():continue
                        if not suffix:row['status']='tested'
                        for name,v in score(d,[0],[tc],3.,0.,False).items():
                            row[name+suffix]=bool(v[0])
        events.append(row)
    a=pd.DataFrame(events)
    a.to_csv(result/'audit_events.csv',index=False)
    for group,file in [(exposures,'joint_ccd'),(windows,'contact'),(raw,'image_samples')]:
        if group:pd.concat(group,ignore_index=True).to_csv(result/(file+'.csv'),index=False)
    print(a.groupby(['route','status']).size(),flush=True)
    if not eligible:return
    d=pd.concat(eligible,ignore_index=True)
    # Remove all selected encounters from the injection pool.
    blocked=d.groupby(['star','transit']).reported_target.transform('any')
    noise=baseline(d[~blocked].copy())
    m=matrix(noise)
    print('Noise', len(m['star']),len(set(m['star'][:,0])),m['usable'].sum(),flush=True)
    if draws and len(m['star']):
        calibrate(m,result,draws,20261222)
        np.savez_compressed(result/'noise.npz',**{k:m[k] for k in ['star','transit','tcb_s','flux','base','sigma','image_rate','im_base','im_sigma','usable']})
        if a.testable.any():print(a.loc[a.testable].groupby('route')[['single','pair','single_image','pair_image']].sum())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fits',type=Path,default=Path('fits'))
    p.add_argument('--results',type=Path,default=Path('results'))
    p.add_argument('--draws',type=int,default=100000)
    o=p.parse_args();o.results.mkdir(exist_ok=True)
    inputs=pd.read_csv('targets.csv',dtype={'transit_id':str})
    ext=pd.read_csv('external.csv',dtype={'transit_id':str})
    audit(inputs,ext,o.fits,o.results,o.draws)
