"""One additional planet in unmodified data. Control peaks are astrophysical plus noise."""
from recoveries import *
from search import NLOW,NPRIMARY
from collections import Counter

def limits(p,corr):
    if p=='primary':
        src='correlated_calibration' if corr else 'calibration'
        cal=read(R/(src+'.csv'))
    else:
        cal=[r for r in read(R/'low_calibration.csv') if r['run']==('lines_corr' if corr else 'lines')]
    return {k:float(v['threshold']) for k,v in by(cal,'channel').items()}

def setup(p,a):
    m=arr(read(R/'windows.csv'),'msun')[a['star']]
    if p=='lines':return {label:a['group']==j+1 for j,label in enumerate(ZONES)},np.ones(len(m))
    valid=(a['group']==1)&(a['minimum']>=.30)&(a['minimum']<20.)
    inside=np.log10(a['a']/(2.7*m))
    mask=np.array([int(t['star']) for t in read(R/'masses.csv') if t['role']=='plot'])
    real=np.isin(a['star'],mask)
    lab={}
    for key,sel in [('all',valid),('jupiter',valid&(a['q']>=.5)&(a['q']<2.)),('heavy',valid&(a['q']>=5)&(a['q']<20.))]:
        for region,z in [('full',True),('inside',abs(inside+.15)<.075),('center',abs(inside)<.075),
                        ('outside',abs(inside-.15)<.075),('plot',real),('other',~real)]:
            lab[key+'_'+region]=sel&z
    return lab,rweight(a['e'])

def compare(p):
    counts=[];joint=[];baseline=[]
    for tag in [p,p+'_corr',p+'_intact']:
        a=load(R/('search_'+tag+'.npz'))
        cut=limits(p,tag!=p)
        zones,w=setup(p,a)
        h=criteria(a,cut)
        intact=tag.endswith('intact')
        flat=np.isfinite(a['joint_stat'])
        indices=np.flatnonzero(a['trial']==0)
        if intact:
            # There are NNULL repeated copies of the same measurements. Count each host once.
            tests=by([r for r in read(R/'search_observed_primary.csv') if r['role']=='raw'],'star')
            for chan in LABELS:
                for suffix in ['_stat','_p']:
                    key=chan+suffix
                    reference=[number(tests[str(k)][key]) for k in a['star'][indices]]
                    np.testing.assert_allclose(a[key][indices],reference,rtol=1e-4,atol=2.e-5,equal_nan=True)
                arr1=a[chan+'_stat'][indices]
                for label,lim in [('independent',limits(p,False)),('correlated',cut)]:
                    seen=arr1[np.isfinite(arr1)]
                    baseline.append(dict(parent=p,threshold=label,channel=chan,n=len(seen),above=np.sum(seen>lim[chan]),fraction=np.mean(seen>lim[chan])))
            res,_=summarize(a,tag,cut,zones,w)
            counts.extend(res)
        stride=NNULL+(7*NLOW if p=='lines' else NPRIMARY)
        loc=(np.arange(len(flat))//stride)*stride
        for win,z in zones.items():
            use=z&flat
            def avg(b):return np.average(b[use],weights=w[use])
            for key in ['within20','accurate']:
                rv,g,j=[h[c][key] for c in LABELS]
                row=dict(run=tag,window=win,metric=key,n=use.sum(),rv=avg(rv),astrometry=avg(g),
                           both=avg(rv&g),product=avg(rv)*avg(g),either=avg(rv|g),joint=avg(j),
                           only_rv=avg(rv&~g),only_astrometry=avg(g&~rv),neither=avg(~rv&~g),
                           new_joint=avg(j&~rv&~g),lost_joint=avg(~j&(rv|g)))
                if intact:
                    for chan,hits in zip(LABELS,[rv,g,j]):
                        coincidence=h[chan]['detected'][loc]&(abs(a[chan+'_p'][loc]/a['p']-1.)<=(.05 if key=='accurate' else .20))
                        row[chan+'_control_match']=avg(coincidence)
                        row[chan+'_new']=avg(hits&~coincidence)
                joint.append(row)
    save(R/('paired_'+p+'.csv'),joint)
    save(R/('intact_'+p+'.csv'),counts)
    save(R/('intact_control_'+p+'.csv'),baseline)
    for z in counts:
        if z['window'] in ['central','all_full','jupiter_full','heavy_full']:
            print('intact',z['window'],*[round(z[k],4) for k in ['rv_accurate','joint_accurate','gain','cluster_se']],flush=True)

def lines():
    """Prioritize recovery and measure confusion. The 89-star list remains unchanged."""
    targets=by(read(D/'low_mass_targets.csv'),'host')
    st=read(R/'windows.csv')
    signals=by([s for s in read(R/'search_observed_primary.csv') if s['role']=='raw'],'star')
    anchor=groups(read(D/'anchors.csv'),'host')
    control=limits('lines',True)
    records=[];mat=[]
    for tag in ['lines','lines_corr','lines_intact']:
        sim=load(R/('search_'+tag+'.npz'))
        cuts=limits('lines',tag!='lines')
        h=criteria(sim,cuts)
        for i,j in idx_by(sim['star']).items():
            star=st[i];name=star['host'];r=targets[name];raw=signals[str(i)]
            assert r['dr4']==star['dr4']
            paired=int(star['ast_ok'])
            entry=dict(host=name,run=tag,star=i,primary=star['primary'],msun=star['msun'],paired=paired)
            orbit=sim['group'][j]
            refs=np.array([period(2.7*float(star['msun']),float(star['msun']),sim['q'][j]),np.full(len(j),1400.),
                          period(2.45,float(star['msun']),sim['q'][j])])
            for channel in ['rv','joint']:
                if not paired and channel!='rv':continue
                p=sim[channel+'_p'][j]
                best=np.argmin(abs(np.log(p[None,:]/refs)),axis=0)
                acc=h[channel]['accurate'][j]
                ok=h[channel]['within20'][j]
                right=[]
                for k,z in enumerate([4,6,5]):
                    select=orbit==z
                    right.append(np.mean((ok&(best==k))[select]))
                    mat.append(dict(run=tag,channel=channel,truth=['line','period','radius'][k],star=i,paired=paired,
                       line=np.mean((ok&(best==0))[select]),period=np.mean((ok&(best==1))[select]),
                       radius=np.mean((ok&(best==2))[select]),missed_or_wrong=np.mean(~ok[select])))
                entry[channel+'_distinguish']=np.mean(right)
                entry[channel+'_worst']=min(right)
                for k,z in enumerate(['inside','central','outside']):
                    entry[channel+'_'+z]=np.mean(acc[orbit==k+1])
            records.append(entry)
    group=groups(records,'host')
    out=[]
    pre=by([v for v in read(R/'low_stars.csv') if v['run']=='lines_corr'],'host')
    for name,r in targets.items():
        white,red,raw=group[name];star=st[red['star']];sig=signals[str(red['star'])]
        rec=dict(host=name,hip=r['hip'],dr4=r['dr4'],primary=star['primary'],surveys=r['surveys'],rv_mass=r['rv_msun'],
              phot_mass=r['phot_msun'],paired=red['paired'],nights=star['nights'],years=float(star['span'])/YEAR,transits=star['visits'],
              hip_scans=star['history'],jitter=star['jitter'],ra_deg=r['ra_deg'],dec_deg=r['dec_deg'],line_d=r['line_days'],
              common_d=1400,turnover_d=r['smooth_peak_days'],reflex_mas=r['reflex_mas'],K_mps=r['K_edge_circ_mps'])
        notes=[]
        if not red['paired']:notes.append('check identity and scans')
        if rec['years']<10:notes.append('short baseline')
        if abs(number(star['plx_gap']))>.05:notes.append('parallax mismatch')
        if number(star['ruwe'])>1.4 or number(star['ipd'])>=2:notes.append('astrometry review')
        if not int(star['history']):notes.append('no Hip window')
        if name in anchor:notes.append('review orbit ledger')
        if number(sig['joint_stat'])>control['joint']:notes.append('pre-existing peak')
        rec.update(review=' | '.join(notes),ledger=' | '.join(v['planet'] for v in anchor[name]),
                raw_rv_period=sig['rv_p'],raw_rv_stat=sig['rv_stat'],raw_joint_period=sig['joint_p'],raw_joint_stat=sig['joint_stat'])
        for g,label in [(red,'corr'),(white,'iid'),(raw,'intact')]:
            for k in ['rv_distinguish','joint_distinguish','joint_worst','rv_central','joint_central','joint_inside','joint_outside']:
                rec[label+'_'+k]=g.get(k,'')
        if red['paired']:
            np.testing.assert_allclose(red['joint_distinguish'],float(pre[name]['joint_distinguish']))
            rec['corr_gain']=red['joint_distinguish']-red['rv_distinguish']
            rec['minimum_across_noise']=min(g['joint_distinguish'] for g in [white,red,raw])
        out.append(rec)
    # Descriptive rank based only on injected performance under correlated noise.
    ordered=sorted(out,key=lambda x:(-number(x['corr_joint_distinguish'],-1),-number(x['corr_joint_worst'],-1),x['host']))
    save(R/'followup.csv',[dict(rank=i+1 if t['paired'] else '',**t) for i,t in enumerate(ordered)])
    summary=[]
    for vals in groups([t for t in mat if t['paired']],'run').values():
        for channel,part in groups(vals,'channel').items():
            for truth,z in groups(part,'truth').items():
                summary.append(dict(run=z[0]['run'],channel=channel,truth=truth,n=len(z),**{k:np.mean(arr(z,k)) for k in ('line','period','radius','missed_or_wrong')}))
    save(R/'confusion.csv',summary)
    print('paired',sum(t['paired'] for t in ordered))
    print('joint 3-way recovery, independent/correlated/intact',*[round(np.nanmean(arr(ordered,k+'_joint_distinguish')),3) for k in ('iid','corr','intact')])

if __name__=='__main__':
    import sys
    for name in sys.argv[1:] or ['lines','primary']:
        compare(name)
        if name=='lines':lines()
