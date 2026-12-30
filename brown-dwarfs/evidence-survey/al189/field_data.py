"""Single transit summary for ESA multi-source XML or legacy epoch CSV.
Apply the same AGIS and CCD cuts as the main AL 189 comparison and
then check agreement with the original AL 189 single-source result.
"""
from wrap import table
from pathlib import Path
import csv,hashlib,sys
import numpy as np
P=Path(__file__).resolve().parent
def read(path):
    with open(path,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(path,ls):
    with open(path,'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in ls for k in r)))
        w.writeheader();w.writerows(ls)
def link(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def flag(z):
    return False if str(z).lower() in ('false','f','0') else True
def from_csv(v,kind):
    a=str(v).strip('()[]').split(',')
    if kind==bool:return np.array([s.strip().lower() in ('true','t','1') for s in a])
    z=-1 if kind==int else np.nan
    return np.array([kind(s) if s.strip().lower() not in ('none','null','','nan') else z for s in a])
def transit(r,mode):
    if flag(r['blended']):return
    if mode!='peaks' and flag(r['multipeak']):return
    iscsv=isinstance(r,dict)
    def a(k,dtype=float,none=np.nan):
        if iscsv:return from_csv(r[k],dtype)
        return np.ma.asarray(r[k],dtype=dtype).filled(none)
    t=a('obs_time_tcb');ang=np.deg2rad(a('scan_pos_angle'));y=a('centroid_pos_al')
    e=a('centroid_pos_error_al');c=a('colour_factor_al');m=a('used_by_agis_al',bool,False)
    use=m&np.isfinite(t+ang+y+e+c)&(e>0)&(t>0)
    if mode=='strict':
        use[0]=False;use&=(a('ccd_proc_flags',int,-1)&80)==0
    minimum=3 if mode=='strict' else 4
    if use.sum()<minimum:return
    er=e if mode=='strict' else np.hypot(e,np.median(e[use]))
    use&=abs(y-np.median(y[use]))<=5*er
    n=use.sum()
    if n<minimum:return
    weight=e[use]**-2
    def av(z):return np.average(z[use],weights=weight)
    fm=1./np.sqrt(weight.sum())
    chi=weight@((y[use]-av(y))**2)/(n-1.)
    return dict(source_id=str(r['source_id']),transit_id=int(r['transit_id']),mode=mode,
        day=(av(t)+float(r['obs_time_bary_corr']))/8.64e13,
        y=av(y),u=av(np.sin(ang)),v=av(np.cos(ang)),pf=float(r['parallax_factor_al']),colour=av(c),
        formal=fm,scaled=fm*np.sqrt(max(1.,chi)),n=n,chi=chi,multi=int(flag(r['multipeak'])))
def capture():
    d=P.parent.parent/'moons'/'observed'
    idx=[];fields=[]
    for k in (0,1):
        f=d/('control0525_%d.csv'%k)
        fields+=read(f);idx.append(dict(file=f.name,sha256=link(f),n=len(read(f))))
    ids={r['source_id'] for r in fields};assert len(ids)==16
    save(P/'field'/'control16.csv',fields)
    f=d/'field0525.csv'
    x=[r for r in read(f) if r['source_id'] in ids];assert len(x)==16
    save(P/'field'/'control16_meta.csv',x)
    idx.append(dict(file=f.name,sha256=link(f),n=16))
    save(P/'field'/'legacy.csv',idx)
def field(key,done):
    F=P/'field'
    output=F if key=='small' else F/key;output.mkdir(exist_ok=True)
    data=[];stamps=[]
    b='4649547258951535232'
    x=P/'data'/(b+'_EPOCH_ASTROMETRY.votable')
    _,t=table(x)
    meta={b:next(r for r in read(P/'data'/'sources.csv') if r['source_id']==b)}
    old={r['source_id']:r for r in read(F/'control16_meta.csv')}
    new={r['source_id']:r for r in read(F/(key+'_sample.csv'))}
    rows={b:list(t)}
    if key=='small':
        for r in read(F/'control16.csv'):rows.setdefault(r['source_id'],[]).append(r)
    full=set()
    for src in read(F/(key+'_requests.csv')):
        path=F/src['file']
        if not path.exists() or b'</VOTABLE>' not in path.read_bytes()[-80:]:
            if done:raise IOError(src['file'])
            continue
        _,table0=table(path)
        ids={k for k,r in new.items() if r['file']==src['file']}
        present={str(s) for s in table0['source_id']}
        assert present<=ids and not full&ids
        full.update(ids)
        for k in present:
            subset=table0[table0['source_id']==int(k)]
            assert len(subset)>0 and len(set(subset['transit_id']))==len(subset)
            rows[k]=list(subset)
        stamps.append(dict(file=src['file'],requested=len(ids),received=len(present),rows=len(table0),sha256=link(path)))
    summary=[]
    for s,g in rows.items():
        assert len({int(r['transit_id']) for r in g})==len(g)
        d=(dict(old,**new)|meta)[s];G=float(d['phot_g_mean_mag'])
        rp=float(d['phot_rp_mean_mag'])
        for mode in ('standard','strict'):
            y=[q for r in g if (q:=transit(r,mode))]
            y.sort(key=lambda x:x['day'])
            if s==b:
                truth=[r for r in read(P/'data'/'al.csv') if r['body']=='B' and r['mode']==mode]
                assert len(truth)==len(y)
                for l,h in zip(truth,y):
                    assert int(l['transit_id'])==h['transit_id']
                    assert all(abs(float(l[k])-h[k])<1e-9 for k in 'u v pf y formal scaled colour day'.split())
            data+=y
            summary.append(dict(source_id=s,mode=mode,G=G,G_RP=G-rp,raw=len(g),n=len(y),
              ra=d['ra'],dec=d['dec'],ruwe=d['ruwe'],catalog_parallax=d['parallax'],
              target=int(s==b),near=int(s in full),previous=int(s in old)))
    save(output/'measurements.csv',data);save(output/'sample.csv',summary);save(output/'downloads.csv',stamps)
    print(len(rows),len(data),len(stamps),len(full))
if __name__=='__main__':
    if '--capture' in sys.argv:capture()
    field('red' if '--red' in sys.argv else 'small','--done' in sys.argv)
