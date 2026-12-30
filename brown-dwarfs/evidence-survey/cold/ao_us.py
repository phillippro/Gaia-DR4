"""Put the measured USco 1610-1913 Aa,Ab and B on the same tangent plane."""
from ao_scale import *
from collections import defaultdict
def do(root):
    src={r['i']:r for r in rd(A/'stamps/w34_AB.csv')}
    out=[]
    for p in sorted((A/'solutions').glob('field_w34_*.csv')):
        for s in rd(p):
            h=src[s['i']];d={**s,'mjd':h['mjd']}
            z=[]
            for a in 'xy':
                aa=float(h['a'+a])+float(s[a+'a'])
                ab=aa+float(s['u'+a])
                b=float(h['b'+a])+float(s[a+'b'])
                z.append([aa,ab,b])
            for m in ('sky','raw','other','header','flip','noscale'):
                r=location(root,h,np.array(z),m,m!='noscale')
                for j,k in enumerate(('close','wide')):
                    E,N=r[:,j+1]-r[:,0]
                    for n,v in zip(('E','N','R','PA'),[E,N,np.hypot(E,N),np.degrees(np.arctan2(E,N))%360.]):
                        d['_'.join([k,m,n])]=v
            out.append(d)
    save(A/'us_frames.csv',out)
    by=defaultdict(list)
    for v in out:by[v['model'],v['date'],v['band']].append(v)
    rows=[]
    for (model,date,band),ls in sorted(by.items()):
        r=dict(model=model,date=date,band=band,n=len(ls),ok=sum(int(v['ok'])for v in ls))
        for k in ls[0]:
            if k in ('model','date','band','ok','n','i'):continue
            x=np.array([float(q[k])for q in ls])
            r[k]=np.median(x)
            if k.startswith(('close','wide'))or k in ('dm','held','bflux','gain','dev'):
                r[k+'_sd']=np.std(x,ddof=1)
        r['npos']=sum(float(z['held'])>0. for z in ls)
        rows.append(r)
    save(A/'us_series.csv',rows)
    # Kraus et al. (2008) Keck 9-hole K' measurement, first epoch
    # only. No use of their wide Palomar detection in the likelihood.
    R=145.55;q=np.deg2rad(81.63)
    a=[dict(series='mask',mjd=54257.497,date='2007-06-06',E=R*np.sin(q),N=R*np.cos(q),dm=2.96,
        Ewide='',Nwide='',r=R,pa=81.63,s=1.0,n=16,origin='Kraus et al. 2008, 10.1086/587435')]
    for r in rows:
        if r['model']!='native'or r['band']!='Kp':continue
        a.append(dict(series='image',mjd=r['mjd'],date=r['date'],E=r['close_sky_E'],N=r['close_sky_N'],dm=r['dm'],
            Ewide=r['wide_sky_E'],Nwide=r['wide_sky_N'],r=r['close_sky_R'],pa=r['close_sky_PA'],
            s=2.6,n=r['n'],origin='KOA NIRC2, this reduction'))
    assert len(a)==4
    save(A/'us_epoch.csv',a)
    print('frames',len(out),'means',len(rows),'seasons',len(a))
if __name__=='__main__':do(Path(sys.argv[1]))
