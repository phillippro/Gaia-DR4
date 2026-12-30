"""Collapse the NIRI astrometry, retaining the separate systematic tests."""
from niri_fit import *
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.utils import iers
iers.conf.auto_download=False
def timing(mjd):
    a,d=np.deg2rad([242.63308642499968,-19.218470673270435])
    q=Time(mjd,scale='utc',format='mjd')
    v=get_body_barycentric('earth',q).xyz.to_value('AU')
    return q.tcb.mjd+np.dot(v,[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])*499.0047838/86400.
def reduce():
    hdr,z=getdata()
    groups=defaultdict(list)
    for m in VARIANTS:
        a=rd(DEST/f'fit_all_{m}.csv')
        ids={t['file']for t in hdr if float(t['sec'])<9.}
        assert len(a)==len(ids)and set(r['file']for r in a)==ids
        for r in a:
            h=hdr[int(r['i'])]
            assert r['band']==band(h)
            groups[m,r['date'],r['band']].append(r)
    levels=[];per=[]
    for (m,day,filt),rows in sorted(groups.items()):
        locations=defaultdict(list)
        for r in rows:
            p=asvec(hdr[int(r['i'])],'A')
            which=next((j for j in locations if np.linalg.norm(p-asvec(hdr[int(locations[j][0]['i'])],'A'))<70.),len(locations))
            locations[which].append(r)
        cols='time dm f ratioB shift dev allE allN allS fwhm'.split()+[name for name in rows[0]if name.startswith(('inner_','outer_'))]
        vals=[]
        for i,g in locations.items():
            x=dict(model=m,date=day,band=filt,dither=i,n=len(g),good=sum(int(y['ok'])for y in g),held=sum(float(y['held'])>0. for y in g))
            for k in cols:x[k]=np.median([float(y[k])for y in g])
            per.append(x);vals.append(x)
        d=dict(model=m,date=day,band=filt,n=len(rows),ok=sum(int(y['ok']) for y in rows),nloc=len(vals),
              pos=sum(float(y['held'])>0. for y in rows),bright=sum(int(y['high'])>0 for y in rows))
        for k in cols:
            y=np.array([r[k]for r in vals])
            d[k]=np.median(y)
            if k.startswith(('inner_base_','outer_base_'))or k in ('dm','shift','fwhm'):
                d[k+'_sd']=np.std(y,ddof=1)
        levels.append(d)
    save(NS/'dither.csv',per);save(NS/'levels.csv',levels)
    k=[r for r in levels if r['band'].startswith('K')]
    print(len(per),len(levels),len(k))
    assert len(k)==7*len(VARIANTS)
    epochs=[]
    for day in sorted(set(x['date']for x in k)):
        sample={r['model']:r for r in k if r['date']==day}
        s=sample['psf']
        b=dict(date=day,mjd=s['time'],tcb=timing(s['time']),year=day[:4],band=s['band'],n=s['n'],locations=s['nloc'],bright=s['bright'])
        for m in ('model','odd','psf','kernel','wings','core'):
            for j in ('E','N','sep','PA'):
                b[m+'_'+j]=sample[m]['inner_base_'+j]
        for name in ('base','tied','flat','plus','minus','gemini','header','affine'):
            # Separate three error families. Avoid counting five related
            # versions of the empirical subtraction as independent.
            y=np.array([[sample[m]['inner_'+name+'_'+i] for i in ('E','N')] for m in ('model','odd','kernel')])
            center=np.median(y,axis=0)
            add(b,name,center)
            if name=='base':
                b['spread']=np.max(np.linalg.norm(y[:,None,:]-y[None,:,:],axis=2))
                b['dm']=np.median([sample[m]['dm']for m in ('model','odd','kernel')])
                b['dither_max']=max(sample[m]['inner_base_'+j+'_sd']for m in ('model','odd','kernel')for j in ('E','N'))
                b['wide_E']=s['outer_base_E'];b['wide_N']=s['outer_base_N']
        epochs.append(b)
        print(day,b['n'],b['locations'],*(round(b[v],2)for v in ['base_E','base_N','base_sep','base_PA','spread','dither_max','dm']))
    save(NS/'epochs.csv',epochs)
if __name__=='__main__':reduce()
