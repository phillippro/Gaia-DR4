"""An F606W measurement per visit and comparison with contemporaneous F814W.

This check does not estimate a planet from filter-to-filter differences.
Reference residuals remain in the uncertainty estimate. The two wavelengths
are deliberately kept separate until a joint correlated likelihood is fitted.
"""
from likelihood import read,write,P,D,qrow
import numpy as np
from astropy.time import Time
H=P/'hst606'
MODES='shape fixed focus core wing weighted hot'.split()
def process():
    names=read(H/'observations.csv')
    fits=read(H/'measured.csv')
    assert len(names)==15 and len(fits)==15*len(MODES)
    early={r['frame']:r for r in read(D/'hst.csv') if r['band']=='F606W'}
    assert len(early)==12
    red=read(D/'new.csv')
    red0=set(r['frame'] for r in read(P/'hst'/'observations.csv'))
    assert len(red)==15 and not set(r['frame'] for r in names)&red0
    positions=[];refs=[];table=[];out=[]
    for i,r in enumerate(names):
        assert int(r['visit'])==i
        rows={v['fit']:v for v in fits if v['frame']==r['frame']}
        assert set(rows)==set(MODES)
        if i<12:
            a=early[r['frame']]
            assert int(a['visit'])==i and abs(float(a['t'])-float(r['t']))<.00001
            refs.append(qrow(a,'east_mas','north_mas'))
        positions.append([qrow(rows[mode],'east','north') for mode in MODES])
        for mode in MODES:
            v=rows[mode];x=np.array(qrow(v,'east','north'));d=x-positions[-1][0]
            err=x-refs[-1] if i<12 else None
            table.append(dict(visit=i,frame=r['frame'],fit=mode,east=x[0],north=x[1],shift_e=d[0],shift_n=d[1],
                de=err[0] if i<12 else '',dn=err[1] if i<12 else '',flux_ratio=float(v['flux_B'])/float(v['flux_A']),
                flagged=v['drizzle_flagged'],max_count=v['max_count'],res_scatter=v['res_scatter']))
    positions=np.array(positions);refs=np.array(refs)
    err=positions[:12]-refs[:,None]
    delta=positions-positions[:,:1]
    def floor(z):return max(.60,np.sqrt(np.mean(z**2,axis=0)).max())
    stats=[]
    for k,mode in enumerate(MODES):
        z=err[:,k]
        stats.append(dict(fit=mode,n=12,visit_rms=np.sqrt(np.mean(z*z)),bias_e=z[:,0].mean(),
              bias_n=z[:,1].mean(),rms_e=np.sqrt((z[:,0]**2).mean()),rms_n=np.sqrt((z[:,1]**2).mean()),
              max_offset=np.linalg.norm(z,axis=1).max(),new_max_shift=np.max(abs(delta[12:,k])),floor=floor(z)))
    law=stats[0]['floor']
    for i,r in enumerate(names):
        t,mjd=qrow(r,'t','mjd')
        u,w,v,e=qrow(red[i],'t','east','north','error')
        assert abs(t-u)<.1
        # Although the two filters were observed close together, use
        # individual mid-exposure times in the joint motion likelihood.
        x=positions[i,0];a=x-[w,v];d=np.max(abs(delta[i]))
        sig=np.hypot(law,d)
        loo=floor(np.delete(err[:,0],i,axis=0)) if i<12 else law
        s=next(v for v in table if v['visit']==i and v['fit']=='shape')
        row=dict(visit=i,t=t,east=x[0],north=x[1],error=sig,date=Time(mjd,format='mjd').isot[:10],
             frame=r['frame'],mjd=mjd,shared_floor=law,loo_floor=loo,method_spread=d,
             offset_hr=24.*(t-u),blue_minus_red_e=a[0],blue_minus_red_n=a[1],
             filter_radius=np.linalg.norm(a)/np.hypot(sig,e),flagged=s['flagged'],
             max_electrons=s['max_count'],ratio=s['flux_ratio'],scatter=s['res_scatter'])
        if i<12:
            row.update(de=err[i,0,0],dn=err[i,0,1],cross_radius=np.linalg.norm(err[i,0])/np.hypot(loo,d))
        out.append(row)
    write(H/'by_method.csv',stats);write(H/'by_frame.csv',table);write(H/'by_visit.csv',out)
    print('reference',stats[0])
    print('worst paired comparison',max(q['filter_radius'] for q in out))
    # These are quality alarms, never a clipping rule.
    assert np.max(abs(delta))<4 and law<3. and max(r['filter_radius'] for r in out)<4.,'Inspect flagged exposure(s)'
    write(D/'bluevis.csv',[{k:r[k] for k in ('visit','t','east','north','error','date','frame')} for r in out])
if __name__=='__main__':process()

