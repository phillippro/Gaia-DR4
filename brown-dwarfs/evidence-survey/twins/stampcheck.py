"""Prepare F814W visit means and a measurement-error audit.
The shape estimator is specified before looking at the last visits in
an orbit fit. Never add a second measurement of a published exposure.
"""
from likelihood import *
from datetime import datetime,timedelta
import itertools,hashlib
H=P/'hst';MODES='shape fixed focus core wing weighted hot'.split()
def run():
    obs=read(H/'observations.csv')
    measurements=read(H/'measured.csv')
    base={r['frame']:r for r in read(D/'hst.csv') if r['band']=='F814W'}
    assert len(obs)==len({r['frame'] for r in obs})==len({r['flc_sha'] for r in obs})==30
    assert len(base)==24 and set(base)=={r['frame'] for r in obs if int(r['visit'])<12}
    m={(r['frame'],r['fit']):r for r in measurements}
    assert len(m)==len(measurements)==len(obs)*len(MODES)
    for r in obs:
        f=H/(r['frame']+'_flc.fits.gz')
        assert hashlib.sha256(f.read_bytes()).hexdigest()==r['stamp_sha']
        if r['frame'] in base:
            assert abs(float(base[r['frame']]['t'])-float(r['t']))<2.e-5
        else:assert int(r['visit'])>=12
    x=[];means=[];d=[];method=[]
    for i in range(15):
        a=[r for r in obs if int(r['visit'])==i]
        assert len(a)==2 and abs(float(a[1]['mjd'])-float(a[0]['mjd']))<.25
        pos=np.array([[qrow(m[(r['frame'],k)],'east','north') for k in MODES] for r in a])
        avg=pos.mean(axis=0);sep=pos[0,0]-pos[1,0]
        spread=np.max(np.abs(avg-avg[0]))
        assert np.isfinite(pos).all()
        mjd=np.mean([float(r['mjd']) for r in a])
        iso=(datetime(1858,11,17)+timedelta(days=mjd)).date().isoformat()
        t=np.mean([float(r['t']) for r in a])
        r=dict(visit=i,date=iso,mjd=mjd,t=t,frame1=a[0]['frame'],frame2=a[1]['frame'],east=avg[0,0],north=avg[0,1],
               pair_east=sep[0],pair_north=sep[1],pair_se=np.max(abs(sep))*.5,fit_shift=spread,
               flagged=sum(int(m[z['frame'],'shape']['drizzle_flagged']) for z in a))
        ref=np.full((2,2),np.nan)
        if i<12:
            ref=np.array([qrow(z,'ref_e','ref_n') for z in a])
            assert np.isfinite(ref).all()
            h=avg[0]-ref.mean(axis=0);d.append(h)
            r.update(ref_e=ref[:,0].mean(),ref_n=ref[:,1].mean(),de=h[0],dn=h[1])
        x.append(r);means.append(avg)
        for j,k in enumerate(MODES):
            for l,s in enumerate(a):
                z=pos[l,j]
                method.append(dict(frame=s['frame'],visit=i,fit=k,east=z[0],north=z[1],
                                   de=z[0]-ref[l,0] if i<12 else '',dn=z[1]-ref[l,1] if i<12 else '',
                                   shift_e=z[0]-pos[l,0,0],shift_n=z[1]-pos[l,0,1]))
    d=np.array(d)
    def floor(data):
        # Work with the full discrepancy, including any mean offset.
        # A common floor for both coordinates. Do not subtract the quoted
        # HST errors or divide by the number of exposures a second time.
        return max(.60,np.max(np.sqrt(np.mean(data*data,axis=0))))
    s=floor(d)
    for i,r in enumerate(x):
        loo=floor(np.delete(d,i,axis=0)) if i<12 else s
        raw=np.hypot(r['pair_se'],r['fit_shift'])
        r.update(shared_floor=s,loo_floor=loo,error=np.hypot(max(s,r['pair_se']),r['fit_shift']))
        if i<12:
            r['cross_radius']=np.linalg.norm(d[i])/np.hypot(max(loo,r['pair_se']),r['fit_shift'])
    stats=[]
    for k in MODES:
        g=[a for a in method if a['fit']==k]
        f=np.array([qrow(r,'de','dn') for r in g if r['de']!='']).reshape(12,2,2)
        dev=f.mean(axis=1)
        z=np.array([qrow(r,'shift_e','shift_n') for r in g]).reshape(15,2,2)
        stats.append(dict(fit=k,n=len(f)*2,frame_rms=np.sqrt(np.mean(f*f)),visit_rms=np.sqrt(np.mean(dev*dev)),
            bias_e=dev[:,0].mean(),bias_n=dev[:,1].mean(),rms_e=np.sqrt((dev[:,0]**2).mean()),
            rms_n=np.sqrt((dev[:,1]**2).mean()),max_offset=np.linalg.norm(dev,axis=1).max(),
            new_max_shift=np.max(abs(z[12:].mean(axis=1))),floor=floor(dev)))
    write(H/'by_method.csv',stats);write(H/'by_frame.csv',method)
    write(H/'by_visit.csv',x)
    print(stats[0]);print('loo',max(r['cross_radius'] for r in x[:12]))
    # Eligibility checks expose anomalies for inspection, never prune a point.
    assert all(np.hypot(r['east'],r['north'])>125. and abs(r['pair_east'])<5. and abs(r['pair_north'])<5. for r in x)
    assert s<3 and max(r['fit_shift'] for r in x)<3.
    write(D/'new.csv',[{k:r[k] for k in ('visit','t','east','north','error','date','frame1','frame2')} for r in x])
    print('new',[(r['date'],r['east'],r['north'],r['error']) for r in x[12:]])
if __name__=='__main__':run()
