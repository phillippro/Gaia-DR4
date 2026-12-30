"""Select the independently cached ESA DR4 astrometry in CSV and compare each
transit with the re-queried VOTable. Do not combine the two releases of a datum.
The original cache holds some repeat queries. Check equality before de-duplication.
"""
import csv,sys,hashlib,glob,math,json
import numpy as np
from pathlib import Path
from select_list import P,D,S,rd,save
from collections import Counter,defaultdict
from astropy.io.votable import parse
I=P/'input'; O=S.parent/'moons'/'observed'
Y=365.25;MAS=180.*3.6e6/math.pi
W=rd(P/'selection.csv')
keys={r[k+'_id']:r['key']+k for r in W for k in 'ab'}
def sha(f):
    h=hashlib.sha256()
    with f.open('rb')as g:
        for b in iter(lambda:g.read(512*1024),b''):h.update(b)
    return h.hexdigest()
def cache():
    sources=[];raw=defaultdict(dict)
    for mask in ('ucs_dwarfs','ucs_rset3','ucs_single8','ucs_epoch1','epoch_ucdc[01234678]','counterpart[0-6]'):
        for f in sorted(O.glob(mask+'.csv')):
            subs=[];count=0
            with f.open()as inp:
                for r in csv.DictReader(inp):
                    k=r['source_id']
                    if k not in keys:continue
                    p=int(r['transit_id']);assert p>0
                    if p in raw[k]:
                        assert raw[k][p]==r
                        continue
                    raw[k][p]=r
                    if k not in subs:subs.append(k)
                    count+=1
            if subs:sources.append(dict(name=f.name,sha256=sha(f),sources=' '.join(subs),n=count,service=str(f.with_suffix('.json').relative_to(S.parent))))
    assert set(raw)==set(keys)
    save(P/'cache.csv',sources)
    print('raw',len(raw),sum(len(z)for z in raw.values()),flush=True)
    return raw
def token(v):
    t=v.strip().lower()
    return np.nan if t in ('','null','nan') else 1. if t=='true' else 0. if t=='false' else float(t)
def arr(s):
    a=np.asarray([token(x) for x in s.strip('()').split(',')])
    assert len(a)==10,(s,a)
    return a
def coords(ra,dec):
    a,d=np.deg2rad([float(ra),float(dec)]);x,y=np.cos(a),np.sin(a);z,w=np.cos(d),np.sin(d)
    return np.array([[-y,x,0],[-w*x,-w*y,z],[z*x,z*y,w]])
def reduce(raw,flux):
    st=[];modes='agis all standard strict median'.split()
    for target in W:
        k=target['key'];bl=[]
        for l in 'ab':
            sid=target[l+'_id'];src=raw[sid]
            (ra,dec),={(r['ra0'],r['dec0'])for r in src.values()};b=coords(ra,dec)
            if l=='a':ref=b
            # Rotate the local along-scan direction into the common tangent plane.
            rot=b[:2]@ref.T
            pack=[]
            for i,r in src.items():
                t,y,e,h,cf,ac,fl=map(lambda z:arr(r[z]),('obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','used_by_agis_al','ccd_proc_flags'))
                use=(ac==1)&(e>0)&(t>0)&np.isfinite(t+y+e+h+cf)
                if not use.any():continue
                pf,corr=float(r['parallax_factor_al']),float(r['obs_time_bary_corr'])
                assert abs(pf)<1.1 and abs(corr)<6e11
                m,b0=(int(token(r[s])) for s in ('multipeak','blended'))
                assert m in (0,1) and b0 in (0,1)
                theta=np.deg2rad(h)
                for mode in modes:
                    mask=use.copy()
                    if mode in ['standard','strict'] and m+b0:continue
                    nmin=1 if mode=='agis' else 4
                    if mode=='strict':
                        mask[0]=False;mask&=np.bitwise_and(np.where(np.isnan(fl),-1,fl).astype(int),80)==0
                        nmin=3
                    if mask.sum()<nmin:continue
                    if mode not in ('median','agis'):
                        err=e if mode=='strict' else np.hypot(e,np.median(e[mask]))
                        mask&=abs(y-np.median(y[mask]))<=5.*err
                    n=mask.sum()
                    if n<nmin:continue
                    w=e[mask]**-2;f=w.sum()**-.5
                    def av(a):
                        return np.median(a[mask]) if mode=='median' else np.dot(w,a[mask])/w.sum()
                    q=av(y);chi=w@((y[mask]-q)**2)/max(n-1,1);day=(av(t)+corr)/8.64e13
                    u,v,p=np.array([av(np.sin(theta)),av(np.cos(theta))])@rot
                    # Keep exactly the same (linearized) model as in the main panel.
                    g=dict(key=k,body=l.upper(),source_id=sid,transit_id=i,mode=mode,day=day,t=day-7.5*Y,
                        y=q-p*MAS,u=u,v=v,colour=av(cf),pf=pf,n=n,formal=f,chi=chi,scaled=f*np.sqrt(max(chi,1.)),
                        sigma=np.median(e[mask]) if mode=='median' else np.hypot(f,.2),
                        blended=b0,multi=m,raw=q,shift=-p*MAS)
                    a=flux[sid].get(i,{})
                    for band in ('g','rp','bp'):
                        for prop in ('mag','flux','flux_error'):
                            prop=band+'_'+prop;g[prop]=a.get(prop,np.nan)
                    pack.append(g)
            for mode in modes:
                d=[z for z in pack if z['mode']==mode]
                st.append(dict(key=k,body=l.upper(),source_id=sid,mode=mode,n_raw=len(src),n=len(d),n_ccd=sum(r['n'] for r in d),
                  sigma=np.median([max(r['sigma'],r['scaled'])for r in d]) if d else np.nan,
                  span=np.ptp([r['day']for r in d]) if d else np.nan,n_flag=sum(r['blended'] or r['multi']for r in d),g_obs=sum(np.isfinite(r['g_flux'])for r in d)))
            bl+=pack
        assert len(bl)
        save(I/(k+'.csv'),sorted(bl,key=lambda r:(r['mode'],r['day'])))
    save(P/'visits.csv',st)
    print('visits',[(r['key']+r['body'],r['n']) for r in st if r['mode']=='standard' and r['n']<22])
if __name__=='__main__' and '--build' in sys.argv:
    I.mkdir(exist_ok=True)
    reduce(cache(),defaultdict(dict))
