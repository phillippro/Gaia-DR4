"""Gaia epoch flux checks for 25 resolved pairs and comparison with
periods identified from other measurements. Use epoch IDs, never a
positional nearest-neighbour association between A and B.
"""
from robust_summary import *
import numpy as np
from wide_profile_view import unique
sys.path.insert(0,str(D/'al189'))
from wrap import table
def f(t):return np.ma.asarray(t,dtype=float).filled(np.nan)
def g(x):return float('nan') if x in (None,'') else float(x)
def mad(y):return 1.4826*np.median(abs(y-np.median(y)))
def readseries():
    cat=unique(read('results/pair_peak_test.csv'),'key')
    windows=unique(read('results/window_transits.csv'),'key transit')
    fluxes=[];recovered=[];series=[];rotation=[];cuts=[]
    for folder in ['paired','extended']:
        rots=unique(read(folder+'/data/rotation_modulation.csv'),'source_id')
        for line in read(folder+'/targets.csv'):
            key=line['key']
            if (key,) not in cat:continue
            scans=read(folder+'/input/'+key+'.csv')
            active='all' if key in ['scr83','delorme'] else 'standard'
            for host in ['A','B']:
                sid=line[host.lower()+'_id']
                z=dict(key=key,host=host,sid=sid)
                if (sid,) in rots:
                    r=rots[sid,]
                    rotation.append(dict(**z,n=int(r['num_segments']),valid=int(r['num_valid_segments']),
                        period=g(r['best_rotation_period']),err=g(r['best_rotation_period_error']),fap=g(r['best_rotation_period_fap']),
                        periods=r['segments_rotation_period'],errors=r['segments_rotation_period_error'],faps=r['segments_rotation_period_fap']))
                data=D/folder/'data'/(sid+'_EPOCH_PHOTOMETRY.votable')
                tr,p=table(data)
                ref=tr.get_timesys_by_id('time_frame')
                assert ref.timescale=='TCB' and ref.timeorigin==2455197.5
                assert (p['source_id']==int(sid)).all() and len(np.unique(p['transit_id']))==len(p)
                assoc={str(k):i for i,k in enumerate(p['transit_id'])}
                base=[x for x in scans if x['body']==host and x['mode']==active]
                assert len({x['transit_id']for x in base})==len(base)
                by={x['transit_id']:x for x in base}
                for index,w in enumerate(p['transit_id']):
                    tr=str(w);q=by.get(tr)
                    u=dict(**z,transit=tr,working=int(q is not None))
                    if q:
                        u.update(scan_day=q['day'],u=q['u'],v=q['v'],shift=q['shift'])
                    for band in ('g','bp','rp'):
                        for v in ('obs_time','flux','flux_error'):
                            nm=band+'_'+v;val=float(f(p[nm][index]))
                            if q and v!='obs_time':
                                assert np.isclose(val,g(q[nm]),rtol=3.e-7,equal_nan=True),(key,host,tr,nm,val,q[nm])
                            u[nm]=val
                    fluxes.append(u)
                for v in base:
                    if v['transit_id'] in assoc:continue
                    assert not any(np.isfinite(g(v[k+'_flux']))for k in ['g','bp','rp'])
                for band in ['g','bp','rp']:
                    y=f(p[band+'_flux']);e=f(p[band+'_flux_error']);t=f(p[band+'_obs_time'])
                    use=np.isfinite(y+e+t)&(e>0.)
                    row=dict(**z,band=band,all_visits=len(y),valid=sum(use),scans=len(base),matched=sum(q['transit_id'] in assoc for q in base))
                    if any(use):
                        c=np.median(y[use])
                        if c>0.:row.update(flux=c,mad_ppt=1.e3*mad(y[use])/c,typical_sigma_ppt=1.e3*np.median(e[use])/c)
                    series.append(row)
                if host!='B':continue
                vals=[]
                for x in base:
                    tr=x['transit_id'];q=windows.get((key,tr),{})
                    both=all(isfinite(g(x[k+'_flux']))for k in ['bp','rp'])
                    b=dict(key=key,transit=tr,day=x['day'],projected=x['shift'],grade=int(bool(q)),flag=q.get('flag',''),
                           both=int(both),g=g(x['g_flux']),sigma=g(x['g_flux_error']),asym=q.get('asymmetry',''))
                    vals.append(b)
                bg=floats(vals,'g')
                if len(bg)>2 and median(bg)>0.:
                    med=median(bg);s=mad(np.array(bg))
                    for x in vals:
                        x.update(delta_ppt=1000*(x['g']/med-1.),residual=(x['g']-med)/np.hypot(x['sigma'],s),
                            rank=sum(abs(t-med)>=abs(x['g']-med) for t in bg))
                recovered.extend(vals)
                for tag,av in [('all',vals),('high',[v for v in vals if v['flag']=='1']),
                              ('rest',[v for v in vals if v['flag']=='0']),('ungraded',[v for v in vals if not v['grade']])]:
                    if not av:continue
                    d=dict(key=key,selection=tag,n=len(av),both=sum(x['both'] for x in av),
                        G=len(floats(av,'g')),nearA=sum(abs(float(x['projected']))<1500. for x in av))
                    join(d,av,'delta_ppt residual');cuts.append(d)
    assert len(series)==150 and len(recovered)==1723
    summary('gaia_lightcurves',fluxes)
    summary('gaia_flux_counts',series);summary('gaia_rotation',rotation)
    summary('gaia_flux_windows',recovered);summary('gaia_flux_colours',cuts)
    return fluxes
def candidates():
    freq=unique([r for r in read('results/activity_periods.csv') if r['case'] in ['HIRES','AAT']],'key band')
    peaks=unique([r for r in read('results/photometry_peaks.csv') if r['order']=='1' and r['set']=='all' and r['columns']=='point' and r['series']=='pdc'],'key')
    return {k[0]:{**{'vel_'+n[1]:float(x['P']) for n,x in freq.items() if n[0]==k[0]},
                        'tess':float(w['P'])}for k,w in peaks.items()}
def fixed(fluxes):
    result=[]
    periods=candidates()
    for (k,h),g0 in group(fluxes,'key host').items():
        if k not in periods or h!='A':continue
        for idx in ('g','bp','rp'):
            def a(n):return np.array([g(r.get(n))for r in g0])
            v=a(idx+'_flux');e=a(idx+'_flux_error');t=a(idx+'_obs_time')
            for case in ('all','angle','clip'):
                ok=np.isfinite(t+v+e)&(e>0.)
                if case!='all':ok&=np.isfinite(a('v')+a('u'))
                if case=='clip':ok&=abs(v-np.median(v[ok]))<5.*mad(v[ok])
                N=sum(ok)
                if N<15:continue
                x=t[ok]-2500.;mu=np.median(v[ok])
                y=(v[ok]/mu-1.)*1000.
                s=np.hypot(mad(y),e[ok]*1000./mu)
                B=np.c_[np.ones(N),x/365.25]
                if case!='all':
                    angle=np.arctan2(a('u')[ok],a('v')[ok])
                    B=np.column_stack([B]+[b(j*angle) for j in [1,2,4]for b in [np.sin,np.cos]])
                Q,K=np.linalg.qr(B/s[:,None])
                assert np.min(abs(np.diag(K)))>1.e-7
                wd=y/s;R=wd-Q@(Q.T@wd)
                for lab,p in periods[k].items():
                    V=np.c_[np.sin(2.*np.pi*x/p),np.cos(2.*np.pi*x/p)]/s[:,None]
                    Z=V-Q@(Q.T@V)
                    c=np.linalg.lstsq(Z,R,rcond=None)[0];d=Z@c
                    power=(d@d)/(R@R);frac=(Z*Z).sum()/(V*V).sum()
                    b=np.linalg.lstsq(np.c_[B/s[:,None],V],wd,rcond=None)[0][-2:]
                    assert np.max(abs(c-b))<1.e-8
                    result.append(dict(key=k,band=idx,series=case,n=N,test=lab,P=p,K=np.linalg.norm(c),
                        power=power,transfer=frac,mad_ppt=mad(y),gain=d@d))
    summary('gaia_flux_periods',result)
if __name__=='__main__':fixed(read('results/gaia_lightcurves.csv') if '--reuse' in sys.argv else readseries())
