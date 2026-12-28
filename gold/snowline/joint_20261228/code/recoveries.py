"""Held-out null calibration, host-level uncertainty, and real-signal comparisons."""
from shared import *
from scipy.stats import norm
from search import NNULL
import argparse
LABELS=['rv','gaia','joint']
ZONES=['inside','central','outside','line','fixed_2.45au','fixed_1400d','one_to_ten']

def calibrate(a,tag,transfer=None):
    cuts={}
    out=[]
    for c in LABELS:
        z=a[c+'_stat']
        empty=(a['group']==0)&np.isfinite(z)
        train=empty&(a['trial']<(NNULL//2))
        if tag=='pilot':
            from collections import defaultdict
            seen=defaultdict(int)
            for j in np.flatnonzero(empty):
                star=a['star'][j]
                train[j]=seen[star]<8
                seen[star]+=1
        check=empty&~train
        limit=np.quantile(z[train],.99)
        cuts[c]=limit
        chis=z[check]>limit
        out.append(dict(run=tag,channel=c,threshold=limit,train=train.sum(),test=check.sum(),fp=chis.sum(),false_alarm=chis.mean(),
                   cross_noise=(z[check]>transfer[c]).mean() if transfer else ''))
    return cuts,out

def criteria(a,cuts):
    p=a['p']
    f={}
    for c in LABELS:
        win=a[c+'_stat']>cuts[c]
        err=abs(a[c+'_p']/p-1.)
        f[c]=dict(detected=win,within20=win&(err<=.2),accurate=win&(err<=.05),
           wrong=win&(err>.20),half=win&(abs(err-.5)<.025),harmonic=win&(abs(err-1.)<.1))
    f['either']={k:f['rv'][k]|f['gaia'][k] for k in f['rv']}
    return f

def summarize(a,tag,cuts,zones,weights=None):
    """Standard errors of paired changes resample the star, retaining its whole trial set."""
    paired=np.isfinite(a['joint_stat'])
    inds=a['star']
    feats=criteria(a,cuts)
    rows=[];stars=[]
    for label,zone in zones.items():
        keep=paired&zone
        if not keep.any():continue
        w=weights[keep] if weights is not None else np.ones(keep.sum())
        ids,inv=np.unique(inds[keep],return_inverse=True)
        per_star=np.bincount(inv,w)
        def frac(v):return np.sum(v[keep]*w)/w.sum()
        j=feats['joint']['accurate'];r=feats['rv']['accurate']
        dz=np.bincount(inv,(j[keep]*1.-r[keep])*w)
        diff=dz.sum()/w.sum()
        stderr=np.linalg.norm(dz-diff*per_star)*np.sqrt(len(dz)/max(1,len(dz)-1))/w.sum()
        row=dict(run=tag,window=label,paired_stars=len(ids),trials=keep.sum(),rv_signal=frac(a['signal']>10.),
                 rv_slope_curve=frac(a['trend']>10.),gain=diff,cluster_se=stderr,
                 gained=frac(j&~r),lost=frac(r&~j),missed_by_both=frac(~j&~r))
        for key,v in feats.items():
            for note,y in v.items():
                if key=='either' and note not in ('accurate','within20'):continue
                row[key+'_'+note]=frac(y)
        rows.append(row)
        for k,i in enumerate(ids):
            stars.append(dict(run=tag,window=label,star=i,difference=dz[k]/per_star[k]))
    return rows,stars

def low():
    stats=[];cal=[];rows=[];white=None;per=[]
    m=read(R/'windows.csv')
    for tag in ('lines','lines_corr'):
        a=load(R/('search_'+tag+'.npz'))
        cuts,out=calibrate(a,tag,white)
        if tag=='lines':white=cuts
        cal+=out
        win={n:a['group']==i+1 for i,n in enumerate(ZONES)}
        vals,delta=summarize(a,tag,cuts,win)
        stats.extend(vals)
        per.extend(delta)
        features=criteria(a,cuts)
        for i in np.unique(a['star']):
            star=m[i];ms=float(star['msun'])
            paired=bool(int(star['ast_ok']))
            which=(a['star']==i)
            entry=dict(run=tag,host=star['host'],star=i,survey=star['primary'],msun=ms,gaia=star['visits'],
                   hip_scans=star['history'],nights=star['nights'],rv_jitter=star['jitter'],
                   p_line=period(2.7*ms,ms,1.),p_fixed=period(2.45,ms,1.),paired=int(paired))
            for label in ZONES:
                idx=win[label]&which
                for c in LABELS:
                    entry[label+'_'+c]=features[c]['accurate'][idx].mean() if paired or c=='rv' else ''
            if paired:
                # Distinguish the three centers at the same host mass. Noise and other elements are paired.
                pcs=np.stack([period(2.7*ms,ms,a['q'][which]),np.full(which.sum(),1400.),period(2.45,ms,a['q'][which])])
                for c in ['rv','joint']:
                    outp=a[c+'_p'][which]
                    nearest=np.argmin(abs(np.log(outp/pcs)),axis=0)
                    good=features[c]['within20'][which]
                    agree=0.
                    for ii,group in enumerate((4,6,5)):
                        test=a['group'][which]==group
                        agree+=np.mean((good&(nearest==ii))[test])/3
                    entry[c+'_distinguish']=agree
            rows.append(entry)
        print(tag)
        for row in vals:
            print(row['window'],*(round(row[f],4) for f in ('rv_accurate','gaia_accurate','joint_accurate','gain','cluster_se')))
    save(R/'low_recovery.csv',stats)
    save(R/'low_stars.csv',rows)
    save(R/'low_calibration.csv',cal)

def pilot():
    a=load(R/'search_pilot.npz')
    trial=by(read(D/'pilot.tsv'),'case_id')
    assert set(a['case_id'])==set(trial) and len(a['p'])==2160
    cuts,cal=calibrate(a,'pilot')
    cell=np.array([trial[q]['cell'] for q in a['case_id']])
    zones={k:cell==k for k in sorted(set(cell)-{'null'})}
    zones.update({k:np.char.startswith(cell,k) for k in ('broad','local','annual','boundary')})
    stats,_=summarize(a,'pilot',cuts,zones)
    save(R/'pilot_recovery.csv',stats);save(R/'pilot_calibration.csv',cal)
    print('pilot',cal)
    print([(s['window'],round(s['joint_accurate'],3)) for s in stats[-4:]])

def rweight(e):
    return 2.7*(1-e)**2/(1-.1**3)

def primary():
    a=load(R/'search_primary.npz')
    cuts,cal=calibrate(a,'primary')
    print('thresholds',cuts)
    save(R/'calibration.csv',cal)
    info=read(R/'windows.csv')
    inst=np.array([r['primary'] for r in info])[a['star']]
    m=arr(info,'msun')[a['star']]
    x=np.log10(a['a']/(2.7*m))
    good=(a['group']==1)&(a['minimum']>=.30)&(a['minimum']<20.)
    zones={}
    for lab,sub in [('all',np.ones_like(good)),('jupiter',(a['q']>=.5)&(a['q']<2)),
            ('heavy',(a['q']>=5)&(a['q']<20))]:
        for survey in ('all','AAT','CLS','HARPS'):
            inc=good&sub if survey=='all' else good&sub&(inst==survey)
            for region,s in [('full',True),('1-2',a['a']<2),('2-4',(a['a']>=2)&(a['a']<4)),('4-10',a['a']>=4),
                       ('inside',abs(x+.15)<.075),('center',abs(x)<.075),('outside',abs(x-.15)<.075)]:
                zones[lab+'_'+survey+'_'+region]=inc&s
    stats,_=summarize(a,'primary',cuts,zones,rweight(a['e']))
    save(R/'recovery.csv',stats)
    print('full',[(r['window'],round(r['rv_accurate'],4),round(r['joint_accurate'],4)) for r in stats if '_all_full' in r['window']])
    measured=read(R/'search_observed_primary.csv')
    raw=by([r for r in measured if r['role']=='raw'],'star')
    modes=by(read(R/'rv_modes.csv'),'planet')
    checks=[]
    for rec in measured:
        if rec['role']=='raw':continue
        hit=dict(star=rec['star'],host=rec['host'],role=rec['role'],planet=rec['planet'],p=rec['reference'],
                   rv_ok=modes[rec['planet']]['usable'],survey=info[int(rec['star'])]['primary'])
        for c in LABELS:
            for label,obs in [('raw',raw[rec['star']]),('sub',rec)]:
                p=number(obs[c+'_p'])
                ok=number(obs[c+'_stat'])>=cuts[c]
                hit[c+'_'+label+'_p']=p
                for err in (.05,.20):hit['%s_%s_%02d'%(c,label,round(100*err))]=int(ok and abs(p/float(rec['reference'])-1.)<err)
        hit['rv_signal']=int(float(rec['signal'])>10)
        checks.append(hit)
    save(R/'real_periods.csv',checks)
    for lab,ent in [('plot',[r for r in checks if r['role']=='plot']),('snapshot',[r for r in checks if r['role']=='archive'])]:
        print(lab,len(ent),[(k,sum(r[k] for r in ent)) for k in ['rv_raw_05','rv_sub_05','gaia_raw_05','joint_raw_05','joint_sub_05','rv_sub_20','joint_sub_20','rv_signal']])
if __name__=='__main__':
    import sys
    for job in (sys.argv[1:] or ['low','primary','pilot']):dict(low=low,primary=primary,pilot=pilot)[job]()
