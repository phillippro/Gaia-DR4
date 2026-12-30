"""Reduce Gaia comparison sources onto their native AL sampling grid.

Fit shapes without using an AL centroid. Estimate the TCB day only for
the slow dependence of the optics, never to propagate an orbit. The
time convention is checked directly against the matched science records.
"""
from host_extract import *
def day(tid,j):
    return 1396.84357+2.37037040e-9*(int(tid)>>17)+(j-1)*4.86/86400.
def check():
    rows=[]
    for k in ('w33','a33','w02','w22','a34','a23','a30'):
        z=rd(N/(k+'_images.csv'))
        r=np.array([day(t['tid'],int(t['j']))-float(t['time'])/8.64e13 for t in z])*86400.
        a=np.array([float(t['angle'])-float(t['image_angle'])for t in z])
        a=(a+180.)%360.-180.
        rows.append(dict(key=k,ccds=len(z),mean_s=np.mean(r),rms_s=np.std(r),max_s=max(abs(r)),mean_angle=np.nanmean(a),
                         p99_angle=np.nanquantile(abs(a),.99)))
        print(rows[-1],flush=True)
    save(N/'psf_timing.csv',rows)
    assert max(r['max_s']for r in rows)<2.
def extract(row,stars):
    code=row['file'].split('_')[1];o=row['file'][:-4]
    want=[int(i)for i in row['ids'].split(',')]
    size,ac,cls={'A33':(18,1,2),'B33':(12,1,3),'A34':(18,12,1)}[code]
    # Independent groups by field. Retain every eligible source,
    # including blends and fields with larger fit residuals.
    path=D/'windows'/row['file']
    nc=Counter();labels=[];ids=[];image_data=[];c=Counter();keep=set()
    for (sid,t),g in index(path,want):
        c[sid]+=1
        if str(g['g_class'])!=str(cls):continue
        i=int(stars[sid]['order'])
        assert stars[sid]['field']==code
        r=int(g['ccd_row']);f=1+((int(t)>>15)&3)
        ang=array(g,'scan_pos_angle').ravel()
        flag=nflag(g,'ccd_proc_flags')
        sk=array(g,'background')
        for j in range(2,10):
            if flag[j]!=0:continue
            d=image(g,j)
            if d is None:continue
            y,org,w=d
            if y.shape!=(size,ac):continue
            a=ang[j]if len(ang)>1 else ang[0]
            if not np.isfinite(a)or not np.isfinite(sk[j]):continue
            info=[float(stars[sid][k])for k in ('dmag','dcol')]
            labels.append([i,f,r,j,day(t,j),a,org,w,sk[j],*info])
            ids.append(int(t))
            image_data.append(y.sum(1))
            nc[sid]+=1;keep.add((sid,t))
    assert len(c)==len(want),(c,want)
    lab=np.array(labels,dtype=float)
    Y=np.array(image_data,dtype=np.float32)
    ix=np.lexsort((lab[:,3],ids,lab[:,0]))
    assert len({(a,b,c)for a,b,c in zip(lab[:,0],ids,lab[:,3])})==len(Y)
    np.savez_compressed(N/(o+'.npz'),Z=lab[ix],tid=np.array(ids,dtype=np.int64)[ix],y=Y[ix])
    log=[]
    for sid in sorted(c):
        r=dict(file=row['file'],field=code,sid=sid,order=stars[sid]['order'],nTransit=c[sid],clean=sum(ii==sid for ii,_ in keep),
              windows=nc[sid],geometry=f'{size}x{ac}',gclass=cls,sha256=sha(path),bytes=path.stat().st_size,url=row['url'])
        log.append(r)
    save(N/(o+'.csv'),log)
    print(o,len(want),len(Y),len(keep),flush=True)
def run(strict):
    stars={s['source_id']:s for s in rd(N/'psf_stars.csv')};check()
    assert len(stars)==84
    done=[]
    for r in rd(N/'psf_calls.csv'):
        data=D/'windows'/r['file']
        if not strict and not data.is_file():continue
        out=N/(r['file'][:-4]+'.npz')
        report=out.with_suffix('.csv')
        if not all(x.exists()and x.stat().st_mtime>max(data.stat().st_mtime,Path(__file__).stat().st_mtime)for x in (out,report)):
            extract(r,stars)
        done.extend(rd(report))
    save(N/'psf_retrieval.csv',done)
    print('Sources, transits, good profiles',len(done),sum(int(g['clean'])for g in done),sum(int(g['windows'])for g in done))
    if strict:assert len(done)==len(stars)
if __name__=='__main__':run('--partial'not in sys.argv)

