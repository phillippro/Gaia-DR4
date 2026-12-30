"""Audit the influential HD 107692 visit from individual Gaia CCDs.

Drop the sky mapper and all AF entries carrying any processing bit.
Use either at least three or at least four clean CCDs at every epoch for
both targets. Recompute time, projected basis, parallax and colour.
"""
from ingest import *
import numpy as np
from collections import Counter
key='hd107692';visit='94088766601568292'
def clean():
    name=next(r for r in read(P/'targets.csv') if r['key']==key)
    sid={name[tag.lower()+'_id']:tag for tag in 'AB'}
    obs=read(I/(key+'.csv'))
    standard={x['transit_id']:x for x in obs if x['mode']=='standard'}
    A0=next(x for x in read(D/'gaia.csv') if x['source_id']==name['a_id'])
    B0=a.basis(float(A0['ra']),float(A0['dec']))
    rows=[];ccds=[];qc=[];summary=[]
    for f in read(D/'epochs.csv'):
        k=f['transit_id']
        if f['source_id'] not in sid or k not in standard:continue
        target=sid[f['source_id']];r=standard[k]
        assert f['source_id']==r['source_id'] and target==r['body']
        S=a.basis(*[float(f[p]) for p in ('ra0','dec0')])
        t,used,y,e,scan,colour,flags=[a.raw(f[z]) for z in ('obs_time_tcb','used_by_agis_al','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','ccd_proc_flags')]
        flags=flags.astype(int)&65535
        mask=(used==1)&(t>0)&np.isfinite(t+y+scan+colour+e)&(e>0)
        mask&=abs(y-np.median(y[mask]))<=5*np.hypot(e,np.median(e[mask]))
        assert mask.sum()==int(r['n'])
        keep=mask&(np.arange(len(mask))>0)&(flags==0)
        for j in np.flatnonzero(mask):
            ccds.append(dict(source_id=f['source_id'],body=target,transit=k,day=r['day'],ccd=j,flags=int(flags[j]),zero=int(keep[j]),
              y=y[j],err=e[j],scan=scan[j],cf=colour[j],ipd=int(flags[j]&15),
              reduced=int(flags[j]&16>0),issue=int(flags[j]&64>0),discard=int(flags[j]&512>0),fallback=int(flags[j]&8192>0)))
        def average(g):
            w=1./e[g]**2
            def av(x):return np.average(x[g],weights=w)
            al=av(y);ft=1/np.sqrt(w.sum());chi=w@((y[g]-al)**2)/max(1,len(w)-1)
            angle=np.deg2rad(scan)
            ts=av(t)/8.64e13+float(f['obs_time_bary_corr'])/8.64e13
            u,v,ref=np.array([av(np.sin(angle)),av(np.cos(angle))])@S[:2]@B0.T
            return dict(day=ts,t=ts-7.5*365.25,y=al-ref*a.MAS,u=u,v=v,raw=al,shift=-ref*a.MAS,
                     formal=ft,scaled=ft*np.sqrt(max(1.,chi)),sigma=np.hypot(ft,.2),n=len(w),chi=chi,colour=av(colour))
        old=average(mask)
        assert max(abs(float(r[s])-z) for s,z in old.items())<5.e-6
        x=dict(source_id=r['source_id'],body=target,transit=k,t=old['t'],day=old['day'],n=old['n'],kept=keep.sum(),
           standard=old['y'],std_err=np.hypot(.20,old['scaled']),chi=old['chi'],gmag=r['g_mag'],rp=r['rp_mag'])
        if keep.any():
            upd=average(keep)
            x.update(clean=upd['y'],clean_err=np.hypot(.20,upd['scaled']),delta=upd['y']-old['y'],chi_clean=upd['chi'])
            if keep.sum()>=3:
                row=r.copy();row.update(upd);rows.append(row)
        qc.append(x)
    assert len({x['transit'] for x in qc})==len(qc)==len(standard)
    for tag in 'AB':
        q=[r for r in qc if r['body']==tag]
        n=np.array([r['kept'] for r in q])
        summary.append(dict(body=tag,original=len(q),n_clean3=sum(n>=3),n_clean4=sum(n>=4),exact3=sum(n==3),ccd=sum(int(r['n']) for r in q),ccd_clean=sum(n)))
        print(tag,Counter(n))
    win,=[r for r in qc if r['transit']==visit]
    assert win['kept']==3 and win['n']==6
    print(win)
    ref=P.parent/'results'
    save(I/'hd107692good.csv',sorted(rows,key=lambda r:r['t']))
    save(I/'hd107692pure.csv',sorted([r for r in rows if r['n']>=4],key=lambda r:r['t']))
    save(ref/'hd107692_ccd.csv',ccds);save(ref/'hd107692_quality.csv',qc);save(ref/'hd107692_selection.csv',summary)
if __name__=='__main__':clean()
