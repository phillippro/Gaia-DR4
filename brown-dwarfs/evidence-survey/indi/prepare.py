"""Read-only inputs from the two earlier epsilon Indi reductions.

Recheck the Gaia CCD data against the independent compressed measurements.
Use observations exactly once. Catalog solutions are never extra data.
"""
from pathlib import Path
from collections import Counter
import csv,hashlib,json
import numpy as np
D=Path(__file__).resolve().parent
O=D.parents[2]/'epsilon-indi'/'observed'
K=D.parents[1]/'companion-data'
Y=365.25
MAS=648.e6/np.pi
IDS=('6412596012147286784','6412596012148550528','6412595290592307840')
ledger={}
def record(p,url=''):
    name=str(p.relative_to(D.parents[2]))
    sha=hashlib.sha256(p.read_bytes()).hexdigest()
    ledger[name]=dict(source=name,sha256=sha,bytes=p.stat().st_size,url=url)
    return sha
def read(p):
    if p not in ledger:record(p)
    return list(csv.DictReader(p.open()))
def write(name,rows):
    with (D/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for u in rows for k in u)))
        w.writeheader();w.writerows(rows)
def cols(rows,keys):
    return np.array([[float(r[k]) for r in rows] for k in keys.split()])
def triad(r):
    a,d=np.deg2rad([float(r['ra0']),float(r['dec0'])])
    return np.array([[-np.sin(a),np.cos(a),0],
        [-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)],
        [np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]])
def parse(s):return s[1:-1].replace(' ','').split(',')
def gaia():
    g=read(K/'input'/'indi_gaia.csv')
    ref={r['transit']:r for r in g}
    stars=[];more=[];rows=[];errors=[]
    for i,sid in enumerate(IDS[:2]):
        detail,=(O/'cache').glob('epoch_'+sid+'*.json')
        info=json.loads(detail.read_text());src=detail.with_suffix('')
        assert record(src,info['url'])==info['sha256']
        a=list(csv.DictReader(src.open()))
        assert len({r['transit_id'] for r in a})==len(a)
        cur=triad(a[0])
        if i==0:center=cur
        for r in a:
            assert r['source_id']==sid and np.max(abs(triad(r)-cur))<1.e-13
            t=r['transit_id']
            if r['blended']=='true' or r['multipeak']=='true':continue
            k=np.array([h=='true' for h in parse(r['used_by_agis_al'])])
            if k.sum()<3:continue
            v=ref[t]
            assert v['host']==['Ba','Bb'][i] and k.sum()==int(v['n'])
            arr=lambda f:np.array([float(z) if z else np.nan for z in parse(r[f])])[k]
            s=arr('centroid_pos_error_al');assert min(s)>0.
            ang=np.deg2rad(arr('scan_pos_angle'))
            ew,ns,z=(np.c_[np.sin(ang),np.cos(ang)]@cur[:2]@center.T).T
            corr=float(r['obs_time_bary_corr'])/8.64e13
            day=arr('obs_time_tcb')/8.64e13
            pf=float(r['parallax_factor_al']);cl=arr('colour_factor_al')
            y=arr('centroid_pos_al')-MAS*z
            med=np.median
            comp=(med(day),med(ew),med(ns),pf,med(y),med(s),2010.+(med(day)+corr)/Y)
            err=np.abs(np.array(comp)-cols([v],'day u v pf y sig year').ravel())
            errors.append(err)
            assert err[4]<.00003 and max(np.delete(err,4))<.00000005,(sid,t,err)
            # Colour derivatives are estimated per scan. The formal
            # alternative uses CCD weights and a separate transit floor.
            near=abs(y-med(y))<4.*np.hypot(s,.3)
            assert sum(near)>=2
            weight=near/(s*s);avg=lambda x:np.average(x,weights=weight)
            for red in ['median','weighted']:
                op=med if red=='median' else avg
                dt=op(day)+corr-7.5*Y
                h=dict(stream=red,source=sid,t=dt,x=op(ew),y=op(ns),obs=op(y),
                      sd=med(s) if red=='median' else weight.sum()**(-.5),
                      pf=pf,col=op(cl),side=i,
                      width=0.,pair=int(v['pair']),kind=['Ba','Bb'][i],label=t,
                      n=int(k.sum()),keep=sum(near) if red=='weighted' else int(k.sum()))
                assert np.isfinite(h['col'])
                rows.append(h)
    a=[r for r in rows if r['stream']=='median']
    assert len(a)==len(g)==102
    assert len(set(v['pair'] for v in a))==57
    for i in set(v['pair'] for v in a):
        u=[v for v in a if v['pair']==i]
        assert len({v['side'] for v in u})==len(u)
        if len(u)==2:assert abs(u[1]['t']-u[0]['t'])<30./86400.
    print('Gaia',Counter(r['kind'] for r in a),'max difference',np.max(errors,axis=0))
    write('visits',sorted(rows,key=lambda q:(q['stream'],q['pair'],q['side'])))
    write('verify',[dict(quantity=k,max_error=u) for k,u in zip('day east north parallax_factor value median_error year'.split(),np.max(errors,axis=0))])
def naco():
    p=D/'raw'/'Chen2022.tsv'
    url=next(r.split('request=')[1].split()[0] for r in p.read_text().splitlines() if 'request=' in r)
    record(p,url)
    checks=[]
    for r in p.read_text().splitlines():
        v=r.strip().split('\t')
        if len(v)==6 and v[0].isdigit():checks.append([float(w) for w in v[1:]])
    old=read(K/'input'/'indi_relative.csv');a=read(K/'results'/'indi_naco_log.csv')
    assert len(old)==len(a)==len(checks)==32
    b=np.array(checks);b[:,1:3]*=1000.
    for tab,t in [(old,'year'),(a,'printed_year')]:
        np.testing.assert_allclose(cols(tab,t+' sep_mas err_sep_mas pa_deg err_pa_deg').T,b,rtol=0.,atol=1.e-10)
    return a
def images():
    b=[];year=lambda t:(float(t)-2017.5)*Y
    def point(kind,t,q,d,delta,sa,sb,width,label,edge=False):
        s,c=np.sin(q),np.cos(q)
        base=dict(kind=kind,t=year(t),width=float(width),label=label,edge=int(edge))
        b.extend([dict(base,x=s,y=c,obs=d,sd=sa,dir=0),dict(base,x=c,y=-s,obs=delta,sd=sb,dir=1)])
    a=naco()
    for row in a:
        pa,r,dr,dpa=cols([row],'pa_deg sep_mas err_sep_mas err_pa_deg').ravel()
        point('NACO',row['mid_year'],np.deg2rad(pa),r,0.,dr,r*np.deg2rad(dpa),
               row['width_d'],row['date'],row['n_short']=='True')
    book=read(K/'results'/'indi_epochs.csv')
    for h in book:
        x,y,z=cols([h],'east north sigma_mas').ravel()
        point(h['instrument'],h['year'],np.arctan2(x,y),np.hypot(x,y),0.,z,z,h['days'],h['date'])
    extra=[h for h in read(K/'results'/'indi_extra.csv') if h['adopt']=='True']
    assert len(extra)==5 and not {r['date'] for r in a}&{h['date'] for h in extra}
    for h in extra:
        x,y,s,t=cols([h],'east north sigma_r sigma_t').ravel()
        point('Jextra',h['year'],np.arctan2(x,y),np.hypot(x,y),0.,s,t,h['width_d'],h['date'])
    for h in read(K/'results'/'fors_epochs.csv'):
        assert h['accepted']=='True'
        x,y,u,v,s=cols([h],'u v projected zenith uncertainty').ravel()
        assert abs(x*x+y*y-1.)<1.e-8
        b.append(dict(kind='FORS2',t=year(h['year']),width=float(h['width_d']),label=h['date'],
                     edge=0,x=x,y=y,obs=u,sd=s,dir=2))
    assert len(b)==101 and len({(v['kind'],v['label'],v['dir']) for v in b})==101
    print('NACO',len(a),'rows match',Counter(t['kind'] for t in b))
    write('images',sorted(b,key=lambda r:(r['t'],r['dir'])))
def primary():
    # Compress the independent stellar fit to a Gaussian constraint on the
    # parallax of the B pair. Difference in depth stays uncertain.
    a=read(K/'results'/'india_transits.csv')
    assert len(a)==83 and {r['source_id'] for r in a}=={IDS[-1]}
    meta=read(K/'raw'/'india_cat.csv')
    e,h=[next(r for r in meta if r['source_id']==x) for x in [IDS[2],IDS[0]]]
    ra,dec,pl,rv=cols([e],'ra dec parallax rv_used_in_astrometry').ravel()
    dr=(float(h['ra'])-ra)*np.cos(np.deg2rad(dec))
    sep=np.deg2rad(np.hypot(dr,float(h['dec'])-dec))
    y,u,v,t,pf,c,f=cols(a,'y u v year pf colour formal')
    t-=2017.5
    g=1.-t*rv*86400.*Y/149597870.7*pl/MAS
    z=[]
    for deg in [2,3]:
        for jitter in [.1,.3]:
            X=np.c_[u,v,t*g*u,t*g*v,pf*g,c,t*t*u/2,t*t*v/2]
            if deg==3:X=np.c_[X,u*t**3/6,v*t**3/6]
            s=np.hypot(f,jitter);A=X/s[:,None]
            m=np.linalg.lstsq(A,y/s,rcond=None)[0];C=np.linalg.inv(A.T@A)
            chi=np.sum(((y-X@m)/s)**2)
            for scale in [1.,3.]:
                sd=np.sqrt(C[4,4])
                d=dict(degree=deg,floor=jitter,n=len(a),chi=chi,dof=len(a)-len(m),
                      depth_scale=scale,mean=m[4],sigma=sd,depth=sep*pl*scale,
                      sigma_final=np.hypot(sd,sep*pl*scale))
                z.append(d)
    print('Primary',z[0])
    write('primary',z)
if __name__=='__main__':
    gaia();images();primary();write('inputs',ledger.values())
