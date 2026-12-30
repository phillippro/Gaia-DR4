"""Compare simultaneous ZTF fluxes and regularize the relative zero point.

Reference stars exclude B, its close TESS neighbour N and the subject
of the test. Keep every signed measurement, including below-threshold
fluxes. No cut on source S/N, dip depth or formal outlier significance.
The optional image-quality cut uses only metadata and reference stars.
"""
from select_list import P,rd,save
from collections import defaultdict
import numpy as np,sys,os
from types import SimpleNamespace
R=P/'ffi'/'forced'
SITES='ABNCDHJKLM'
VERSIONS={'main':('ensemble','psf'),'ap20':('ensemble','ap20'),
'ap30':('ensemble','ap30'),'ap45':('ensemble','ap45'),'header':('header','psf'),
'zero':('zero','psf'),'noA':('noA','psf')}
def read(parts,band):
    plan={r['pid']:r for r in rd(R/'plan.csv') if r['filtercode']==band}
    meta=[];data=defaultdict(dict);taken=set()
    stat=[];edges=[]
    for j in parts:
        frames=rd(R/f'part{j}.csv')
        path=R/f'force{j}'
        count=(len(frames)+3)//4
        keep=[r for r in frames if r['pid']in plan]
        if not keep:continue
        meta+=keep
        assert len(list(path.glob('fit_*.csv')))==count
        for i in range(count):
            sub=frames[i*4:i*4+4]
            ids={r['pid']for r in sub}
            if not (ids&plan.keys()):continue
            status=rd(path/f'status_part{j}_{i}.csv')
            assert {r['pid']for r in status}==ids
            stat.extend(r for r in status if r['pid']in plan)
            for row in rd(path/f'fit_part{j}_{i}.csv'):
                assert row['pid']in ids and row['site']in SITES
                h=row['pid']
                if h not in plan:continue
                for col in ('response','leakage','inject'):assert abs(float(row[col]))<2.e-5
                k=(row['mode'],row['method'],row['site'])
                assert h not in data[k]
                data[k][h]=row
                taken.add(h)
    meta.sort(key=lambda r:float(plan[r['pid']]['btjd']))
    ids=[r['pid']for r in meta]
    assert len(ids)==len(set(ids)) and set(ids)==taken
    epoch=[plan[i]for i in ids]
    index={v:i for i,v in enumerate(ids)}
    m=len(ids)
    col=lambda k:np.array([float(r[k])for r in epoch])
    good=col('infobits')<33554432
    quiet=good&(col('edge')==0.)
    positions={r['pid']:r for r in stat if r['site']=='B'}
    for i,r in enumerate(meta):
        h=r['pid']
        if h in positions:
            value=positions[h];reason='ok'
            if (h not in data['ensemble','psf','B']):
                reason='unavailable'
                if int(value['saturated']):reason='saturated'
                elif int(value['missing'])or float(value['edge'])<4.:reason='edge'
        else:reason='no_window'
        edges.append(dict(pid=h,band=band,magnitude=epoch[i]['B'],in_catalog=epoch[i]['in_cat'],
            quality=int(good[i]),in_box=epoch[i]['on'],status=reason,
            p9=epoch[i]['p9'],p14=epoch[i]['p14'],p69=epoch[i]['p69']))
    return SimpleNamespace(ids=ids,epoch=epoch,m=m,meta=meta,index=index,good=good,quiet=quiet,
          data=data,time=col('btjd'),dt=col('exptime')/86400.,band=band,receipts=edges)
def rows(d,method):
    mode,kind=VERSIONS[method]
    values=[]
    for name in SITES:
        # For variants with alternative PSF centres or A excluded the
        # distant comparison stars still use the reference estimator.
        tt=(mode,kind,name)
        if mode=='zero' and name not in 'BN' or mode=='noA'and name not in 'ABN':tt=('ensemble','psf',name)
        q=d.data[tt]
        values.append([q.get(j,{})for j in d.ids])
    return values
def calibrate(d,variant,control='default'):
    g=rows(d,variant)
    def col(k,missing=np.nan):
        return np.array([[float(t.get(k,missing))for t in r]for r in g])
    flux=col('scaled');err=col('unc')
    valid=np.isfinite(flux+err)&(err>0.)
    # Fit a gray multiplicative fluctuation using all available
    # controls with a weak 5% regularizing scale. Flux ratios come
    # from quiet epochs and include the same finite aperture losses.
    med=[];sc=[]
    for i,k in enumerate(SITES):
        pick=valid[i]&d.quiet
        f0=np.median(flux[i,pick])if sum(pick)>=6 else np.nan
        med.append(f0)
        sc.append(.028 if k=='A'else (.05 if k=='C'else .020))
    med=np.array(med)
    x=flux/med[:,None]-1.;s=err/abs(med[:,None])
    var=s*s+np.array(sc)[:,None]**2
    groups={'default':'ADHJLM','silent':'DHJLM','full':'ACDHJKLM','main':'A','none':'',
            'noM':'ADHJL','noAM':'DHJL','noJ':'ADHLM','noL':'ADHJM','noD':'AHJLM','noH':'ADJLM'}
    out={}
    for j,who in enumerate(SITES):
        u=np.array([c in groups[control]and j!=i for i,c in enumerate(SITES)])
        keep=u[:,None]&np.isfinite(x+var)&(med[:,None]>0.)&(s<.28)
        zx=np.where(keep,x,0.)
        noise=np.sqrt(np.where(keep,var,1.))
        w=keep/noise**2
        offset=np.zeros(d.m)
        p0=.05**-2
        for _ in range(5):
            resid=(zx-offset)/noise
            b=w*np.minimum(1.,2.5/np.maximum(1.e-15,abs(resid)))
            prec=p0+b.sum(0)
            offset=(b*zx).sum(0)/prec
        dev=prec**-.5
        if control=='none':dev*=0.
        gain=np.maximum(.3,1.+offset)
        z=flux[j]/gain;sig=err[j]/gain
        used=valid[j]&d.quiet
        level=np.median(z[used])if sum(used)else np.nan
        # Include the uncertainty of the exposure-wide correction
        # using the *typical* source brightness for the variance term.
        sigma=np.hypot(sig,dev*abs(level)/gain)
        out[who]=dict(y=z,s=sigma,raw=flux[j],photon=err[j],gain=gain,s_gain=dev,
            nref=keep.sum(0),level=level,source=g[j],valid=valid[j])
    return out
def save_band(tag,band,parts):
    d=read(parts,band)
    path=R/tag;path.mkdir(exist_ok=True)
    save(path/f'status_{band}.csv',d.receipts)
    logs=[];visit=[];dense={};counts={}
    col=lambda k:np.array([float(r[k])for r in d.epoch])
    dense.update(ids=d.ids,t=d.time,dt=d.dt,good=d.good,quiet=d.quiet,field=col('field'),air=col('airmass'),
        seeing=col('seeing'),night=col('nid'),sky=col('maglimit'),flags=col('infobits'),pid=col('pid'),
        color=[float(v['CLRCOEFF']or np.nan)for v in d.meta],
        inside=col('on'),limb=col('edge'),moon=col('moonillf'))
    for v in ('p9','p14','p69'):dense[v]=col(v)
    controls=('silent','full','none','main')
    if tag.startswith('stable'):controls+=('noM','noAM','noJ','noL','noD','noH')
    for case,ctl in ([(q,'default')for q in VERSIONS]+[('main',k)for k in controls]):
        version=case if ctl=='default'else 'ref'+ctl
        outputs=calibrate(d,case,ctl)
        for site,u in outputs.items():
            if case in ('noA','zero') and site not in 'BN':continue
            if ctl!='default'and site not in 'BNAMJ':continue
            if sum(u['valid']&d.quiet)<8:continue
            name=version+'_'+site+'_'
            for k in ('y','s','valid','gain','nref','level'):dense[name+k]=u[k]
            for label,k in [('width','width'),('offset','offset'),('scatter','scatter'),('edge','edge'),
                 ('x','x'),('ypos','y'),('centrex','dx'),('centrey','dy'),('sn','sn'),('chi','chi')]:
                dense[name+label]=np.array([float(r.get(k,np.nan))for r in u['source']])
            dense[name+'anchors']=np.array([len(q) if (q:=r.get('anchors','none'))not in ('none','header')else 0 for r in u['source']])
            mask=u['valid']&d.quiet
            y=u['y'][mask];e=u['s'][mask]
            dev=1.4826*np.median(abs(y-np.median(y)))
            lab=dict(tag=tag,variant=version,site=site,filter=band)
            logs.append(dict(**lab,frames=d.m,valid=sum(u['valid']),used=sum(u['valid']&d.good),trained=len(y),
                nonpositive=sum(y<=0.),median=np.median(y),scatter=dev,formal=np.median(e),
                typical=np.median(y/e),scatter_z=1.4826*np.median(abs(y-np.median(y))/e),
                cal=np.median(u['gain'][mask]),cal_sd=np.median(u['s_gain'][mask]),refs=np.median(u['nref'][mask])))
            if site not in 'BNACDJLM'or version!='main':continue
            for j in np.flatnonzero(u['valid']):
                q=d.epoch[j];h=u['source'][j]
                v=dict(**lab,pid=d.ids[j],btjd=d.time[j],duration=d.dt[j],field=q['field'],
                  flagged=int(not d.good[j]),catalog=q.get(site,''),B_catalog=int(q['in_cat']),on=q['on'],
                  p9=q['p9'],p14=q['p14'],p69=q['p69'],anchors=h['anchors'],edge=h['edge'],
                  x=h['x'],y=h['y'],width=h['width'],dx=h['dx'],dy=h['dy'],chi=h['chi'],sn=h['sn'])
                v.update({k:u[k][j]for k in ('gain','s_gain','nref','raw','photon')})
                v.update(flux=u['y'][j],sigma=u['s'][j])
                visit.append(v)
    save(path/f'info_{band}.csv',logs);save(path/f'flux_{band}.csv',visit)
    np.savez_compressed(path/f'map_{band}.npz',**dense)
    print(band,d.m,len(logs),len(visit),len(dense),flush=True)
if __name__=='__main__':
    tag,maxpart,filters=sys.argv[1:4]
    band=filters.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    save_band(tag,band,range(1,int(maxpart)+1))
