"""Choose ZTF science images without looking at the light curve.

Use the IRSA sky footprint, so even visits with no detection may be
included. The image selection depends only on coordinates, timing
and observing metadata. Work near J1316 in three ZTF filters.
"""
from select_list import *
from collections import Counter,defaultdict
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
import numpy as np,sys,hashlib,subprocess,gzip
R=D/'field'/'other'/'forced'
OUT=P/'ffi'/'forced'
URL='https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS=199.14115816,57.59705535'
POS='199.14115816,57.59705535'
def clocks():
    a=rd(P/'ffi'/'reBlind'/'peaks_w33_every_B_main_all_1.csv')[0]
    b=rd(P/'ffi'/'dv_ephemeris.csv')[0]
    return {'p9':(float(a['P']),float(a['epoch']),float(a['duration'])),
            'p14':(14.32655645580973,1721.735486794152,.15187162320646355),
            'p69':(float(b['TPERIOD']),float(b['TEPOCH']),float(b['TDUR'])/24.)}
def table(path):
    with path.open()as f:
        for l in f:
            if l.startswith('|'):break
        columns=l[1:-2].split('|')
        m=np.where(np.array(list(l))=='|')[0]
        for line in f:
            if not line.startswith('|'):
                yield {k.strip():line[i+1:j].strip()for k,i,j in zip(columns,m[:-1],m[1:])}
def timing(jd,n):
    t=Time(jd,format='jd',scale='utc')
    a,d=np.deg2rad(list(map(float,POS.split(','))))
    v=np.array([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    t0=t.tdb.jd-2457000.
    dr=v@get_body_barycentric('earth',t,ephemeris='builtin').xyz.to_value(u.km)/299792.458
    return t0+dr/86400.
def get_url(r):
    z=r['filefracday'];f=int(r['field']);c=int(r['ccdid']);k=int(r['qid'])
    a=r['filtercode'];b=r['imgtypecode']
    base='https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/'
    return base+f'{z[:4]}/{z[4:8]}/{z[8:]}/ztf_{z}_{f:06d}_{a}_c{c:02d}_{b}_q{k}_sciimg.fits?center={POS}&size=0.051'
def plan():
    R.mkdir(parents=True,exist_ok=True);OUT.mkdir(exist_ok=True)
    meta=R/'metadata.tbl'
    if not meta.exists():
        subprocess.run(['curl','-fL','--max-time','180','-sS',URL,'-o',str(meta)],check=True)
    h=meta.read_bytes().splitlines()
    rows=list(table(meta))
    count=int(h[1].decode().split('=')[-1])
    assert len(rows)==count and b'OK'in h[2]
    d=sorted([r for r in rows if r['imgtypecode']=='o'],key=lambda r:r['obsjd'])
    assert len(set(r['pid']for r in d))==len(d)
    assert all(str(int(r['expid']))==r['expid'] and len(r['filefracday'])==14 for r in d)
    jd=np.array([float(r['obsjd'])+float(r['exptime'])/172800. for r in d])
    t=timing(jd,len(d))
    base=['pid','expid','filefracday','ccdid','qid','field','imgtypecode','filtercode','obsjd','exptime','infobits','airmass','seeing','maglimit','moonillf','moonesb','nid']
    labels=['p9','p14','p69']
    cat={s:{v['expid']:v for v in rd(D/'field'/'other'/f'w33{s}_ztf.csv')}for s in 'ABCDN'}
    seen=defaultdict(int);entries=[]
    with np.load(P/'ffi'/'pack'/'ground.npz')as f:
        bt={str(v):w for v,w in zip(f['w33B_expid'],f['w33B_t'])}
    for r,h in zip(d,t):
        a={k:r[k]for k in base}
        ex=r['expid']
        a.update(btjd=h,url=get_url(r),path=r['pid']+'.fits.gz',in_cat=int(ex in bt),
                clock=86400.*(h-bt[ex])if ex in bt else '')
        for site,y in cat.items():
            v=y.get(ex,{})
            a[site]=v.get('mag','')
            a[site+'_flag']=v.get('catflags','')
        entries.append(a);seen[ex]+=1
    if '156030188'in seen:
        j,=[r for r in entries if r['expid']=='156030188']
        check=R/'156030188.fits.gz'
        if check.exists()and not (R/j['path']).exists():
            # Initial verified public cutout with the identical query.
            assert j['url']=='https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/2021/0410/301887/ztf_20210410301887_000791_zi_c15_o_q3_sciimg.fits?center=199.14115816,57.59705535&size=0.051'
            check.rename(R/j['path'])
    clocks0=clocks()
    for lab,(p,e,w)in clocks0.items():
        a=(t-e)/p;n=np.rint(a).astype(int);dist=(a-n)*p
        for r,j,x in zip(entries,n,dist):
            r[lab+'_n']=j;r[lab+'_h']=24.*x
            r[lab]=int(abs(x)<.5*(w+float(r['exptime'])/86400.))
    for r in entries:
        r['on']=sum(r[l]for l in labels)
        r['edge']=int(any(abs(r[l+'_h'])<12.*clocks0[l][2]+.80 for l in labels))
        r['same']=0;r['other']=0
    # Include nearby off-event exposures of the same field and filter,
    # preferring matched air mass and seeing. Collect all i-band images
    # for phase controls. Omit g from the bulk set only outside the
    # measured transits. Use no target brightness information.
    for u in entries:
        if not u['on']:continue
        def cost(v):
            return (abs(float(v['airmass'])-float(u['airmass']))/.25+
                    abs(float(v['seeing'])-float(u['seeing']))/.7+
                    abs(v['btjd']-u['btjd'])/55.)
        match=[r for r in entries if not r['edge'] and r['filtercode']==u['filtercode']and
               r['field']==u['field']and r['ccdid']==u['ccdid']and r['qid']==u['qid']and int(r['infobits'])==0]
        for v in match:
            if abs(v['btjd']-u['btjd'])<.43:v['same']+=1
        for v in sorted(match,key=cost)[:3]:v['other']+=1
    for u in entries:
        u['tier']=0 if u['on']else 1 if u['same']else 2 if u['other']else 3 if u['edge']else 4 if u['filtercode']=='zi'else 5
    hits=[r for r in entries if r['on']]
    assert all(abs(r['clock'])<.22 for r in entries if r['clock']!='')
    print('archive',len(d),'unique',len(seen),'B hits',sum(r['in_cat']for r in entries),'clock',max([abs(r['clock'])for r in entries if r['clock']!=''],default=None))
    print('tiers',Counter(r['tier']for r in entries),Counter(r['filtercode']for r in entries))
    for l in labels:
        k=[r for r in entries if r[l]]
        print(l,Counter(r['filtercode']for r in k),Counter(r['filtercode']for r in k if r['in_cat']),len(set(r[l+'_n']for r in k)))
    save(OUT/'plan.csv',sorted(entries,key=lambda r:(r['tier'],{'zi':0,'zr':1,'zg':2}[r['filtercode']],r['obsjd'])))
    save(OUT/'catalogue.csv',[dict(url=URL,raw=len(rows),size=meta.stat().st_size,sha256=hashlib.sha256(meta.read_bytes()).hexdigest(),records=len(d),n=len(seen),matches=sum(r['in_cat']for r in entries),peak=max([abs(r['clock'])for r in entries if r['clock']!=''],default=None))])
if __name__=='__main__':plan()
