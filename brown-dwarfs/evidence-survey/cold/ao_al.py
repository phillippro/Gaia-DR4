"""Reconstruct the native along scans in each source's own tangent plane.

Keep the additional finite, non-AGIS transits separate from the science
likelihood. Environment coordinates are independent diagnostic labels,
never added as a prior to the accepted centroids of their parent.
"""
from select_list import *
import math,hashlib
import numpy as np
from collections import defaultdict
O=S.parent/'moons'/'observed';A=P/'ao'
Y=365.25;C=3.6e6
def token(v):
    t=v.strip().lower()
    return np.nan if t in ('','null','nan') else 1. if t=='true'else 0. if t=='false'else float(t)
def array(v):
    x=np.asarray([token(z)for z in v.strip('()').split(',')])
    assert x.shape==(10,)
    return x
def along(r):
    t,y,err,theta,cf,ok,pix=[array(r[k])for k in ('obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','used_by_agis_al','ccd_proc_flags')]
    mask=(t>0)&(err>0)&np.isfinite(t+y+err+theta+cf)
    used=mask&(ok==1);flag=bool(used.any())
    if flag:mask=used
    if mask.sum()==0:return None
    w=err[mask]**-2
    formal=w.sum()**-.5
    def av(x):return w@x[mask]/w.sum()
    val=av(y);s=w@((y[mask]-val)**2)/max(1,mask.sum()-1)
    if not r['obs_time_bary_corr']or not r['parallax_factor_al']:return None
    d=(av(t)+float(r['obs_time_bary_corr']))/8.64e13
    theta=np.radians(theta)
    return dict(transit=r['transit_id'],t=d/Y-7.5,u=av(np.sin(theta)),v=av(np.cos(theta)),
           pf=float(r['parallax_factor_al']),col=av(cf),n=mask.sum(),multi=int(token(r['multipeak'])),
           blend=int(token(r['blended'])),used=int(flag),formal=formal,sd=formal*np.sqrt(max(s,1.)),y=val,
           ymed=np.median(y[mask]),chi=s,source=r['source_id'],ra0=r['ra0'],dec0=r['dec0'])
def relative(r,g):
    c=math.cos(math.radians(float(r['dec0'])))
    x=(float(g['ra'])-float(r['ra0']))*C*c
    y=(float(g['dec'])-float(r['dec0']))*C
    if not all(g[k]for k in ['parallax','pmra','pmdec']):return math.nan
    return (x+r['t']*float(g['pmra']))*r['u']+(y+r['t']*float(g['pmdec']))*r['v']+r['pf']*float(g['parallax'])
def main():
    stars=rd(P/'targets.csv');cat=rd(D/'environment.csv');base={r['source_id']:r for r in rd(D/'allastro.csv')}
    ix={r[b+'_id']:(r['key'],b.upper())for r in stars for b in 'ab'if r['key']in ['w02','w22','w23','w30']}
    z=defaultdict(dict)
    for h in rd(P/'cache.csv'):
        if not (set(h['sources'].split())&ix.keys()):continue
        path=O/h['name']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==h['sha256']
        with path.open()as f:
            for r in csv.DictReader(f):
                if r['source_id'] in ix:z[r['source_id']][r['transit_id']]=r
    ans=[]
    for sid,pairs in z.items():
        key,lab=ix[sid]
        archive={t['transit_id']:t for t in rd(P/'input'/f'{key}.csv')if t['mode']=='agis'and t['body']==lab}
        sources=sorted([r for r in cat if r['parent_source_id']==sid],key=lambda t:float(t['phot_g_mean_mag']))
        rows=[]
        for num,v in pairs.items():
            q=along(v)
            if q is None:continue
            assert q['used']==int(num in archive)
            if q['used']:
                r=archive[num];assert int(r['n'])==q['n']
                assert abs(float(r['raw'])-q['y'])<1.e-6
                assert abs(float(r['t'])-q['t']*Y)<1.e-6
            q.update(key=key,body=lab,pipeline=relative(q,base[sid]),standard=int(q['used']and not q['multi']and not q['blend']and q['n']>=4))
            if len(sources)>=2:
                a,b=sources[:2];primary=relative(q,a)
                q.update(env1=a['source_id'],env2=b['source_id'],first=primary,delta=relative(q,b)-primary,
                         envResidual=q['y']-primary,dm=float(b['phot_g_mean_mag'])-float(a['phot_g_mean_mag']))
            rows.append(q)
        assert sum(v['used']for v in rows)==len(archive)
        print(key,lab,len(pairs),len(rows),len(archive),sum(q['standard']for q in rows),len(sources))
        ans+=rows
    save(A/'along.csv',sorted(ans,key=lambda r:(r['key'],r['body'],r['t'])),list(dict.fromkeys(k for r in ans for k in r)))
if __name__=='__main__':main()
