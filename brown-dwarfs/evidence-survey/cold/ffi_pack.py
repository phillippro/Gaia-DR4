"""Target-specific BTJD and compact light curves for the time searches."""
from select_list import *
from urllib.parse import urlencode,quote
from scipy.interpolate import CubicHermiteSpline
import numpy as np,sys,subprocess,hashlib,io,math
U=P/'ffi';L=U/'light';B=U/'pack';E=D/'field'/'ephem'
C=299792.458
CASES=('full','basic','grid','image','split','broad')
def query(a,b):
    pars=dict(COMMAND='-95',OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='VECTORS',CENTER='@0',
              START_TIME=f'JD{2457000+a}',STOP_TIME=f'JD{2457000+b}',STEP_SIZE='1 h',REF_PLANE='FRAME',
              REF_SYSTEM='ICRF',OUT_UNITS='KM-S',VEC_TABLE='2',VEC_CORR='NONE',CSV_FORMAT='YES',
              VEC_LABELS='NO',TIME_TYPE='TDB')
    return 'https://ssd.jpl.nasa.gov/api/horizons.api?format=text&'+urlencode({k:"'"+v+"'"for k,v in pars.items()},quote_via=quote)
def ephemeris():
    E.mkdir(exist_ok=True)
    spans={}
    for f in sorted(U.glob('w*_downloads.csv')):
        for r in rd(f):
            s=int(r['sector'])
            a,b=spans.get(s,(1.e5,0))
            spans[s]=(min(a,math.floor(float(r['start']))-1),max(b,math.ceil(float(r['end']))+1))
    src=[];orbit={}
    for s,(a,b) in sorted(spans.items()):
        f=E/f's{s}.txt';url=query(a,b)
        if not f.exists():
            part=f.with_suffix('.part')
            subprocess.run(['curl','-fL','-sS','--max-time','120','--retry','1','-o',str(part),url],check=True)
            assert '$$EOE'in part.read_text()
            part.rename(f)
        data=f.read_text()
        assert all(k in data for k in ('TESS (spacecraft) (-95)','Solar System Barycenter (0)','KM-S','GEOMETRIC cartesian states','ICRF'))
        rows=np.loadtxt(io.StringIO(data.split('$$SOE')[1].split('$$EOE')[0]),delimiter=',',usecols=[0,2,3,4,5,6,7])
        t=rows[:,0]-2457000.;x=rows[:,1:4];v=rows[:,4:]*86400.
        assert t[0]==a and t[-1]==b and np.max(abs(np.diff(t)*24.-1.))<2.e-8
        # Independent subgrid test, predicting alternate states with two-hour spacing.
        pick=np.arange(0,len(t),2)
        z=CubicHermiteSpline(t[pick],x[pick],v[pick],axis=0)
        test=np.max(np.linalg.norm((z(t)-x)/C,axis=1))
        assert test<.01,(s,test)
        src.append(dict(sector=s,start=a,end=b,states=len(t),two_hr_test_s=test,url=url,
                        sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        orbit[s]=CubicHermiteSpline(t,x,v,axis=0,extrapolate=False)
    save(U/'ephemerides.csv',src)
    return orbit
def timing(key,s,ephem):
    with np.load(U/f'{key}_{s}.npz')as z:
        raw=z['time'];time=raw-z['correction'];dt=float(z['dt']);cad=z['index']
    r=[v for v in rd(U/f'{key}_source_map.csv')if int(v['sector'])==s and v['role']in ('A','B')]
    assert [v['role']for v in r]==['A','B']
    x=ephem[s](time)
    vec=[]
    for u in r:
        ra,dec=np.deg2rad([float(u[k])for k in ('ra','dec')])
        years=(2457000.+np.median(time)-2451545.)/365.25-17.5
        ra+=np.deg2rad(float(u['pmra']or 0.)/3.6e6)*years/np.cos(dec)
        dec+=np.deg2rad(float(u['pmdec']or 0.)/3.6e6)*years
        vec.append([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)])
    t=time[:,None]+x@np.array(vec).T/(C*86400.)
    assert np.isfinite(t).all() and np.min(np.diff(t,axis=0))>.98*dt
    delta=(t[:,0]-raw)*86400.
    offset=np.max(abs(t[:,0]-t[:,1]))*86400.
    assert offset<.15 and max(abs(delta))<100.
    return t,dt,dict(key=key,sector=s,n=len(raw),min_s=delta.min(),median_s=np.median(delta),max_s=delta.max(),
               max_diff_AB_s=offset,nominal_s=dt*86400.,cadence_offset_s=np.max(abs(np.diff(time)*86400.-dt*86400.*np.rint(np.diff(time)/dt))))
def combine(t,dt,mask):
    ids=np.flatnonzero(mask);scale=max(1,round(600./(dt*86400.)))
    gap=np.flatnonzero(np.diff(t[ids,0])>1.15*dt)+1
    start=np.concatenate([np.arange(a,b,scale)for a,b in zip(np.r_[0,gap],np.r_[gap,len(ids)])])
    nn=np.diff(np.r_[start,len(ids)])
    offset=ids[start]
    assert np.allclose(ids[np.r_[start[1:]-1,len(ids)-1]],offset+nn-1)
    def avg(x):
        out=np.add.reduceat(x[ids],start,axis=0)
        return (out.T/nn).T
    return offset,nn,avg
def release(k,ephem):
    B.mkdir(exist_ok=True)
    data={};summary=[];stats=[]
    for r in rd(U/f'{k}_downloads.csv'):
        s=int(r['sector'])
        t,dt,info=timing(k,s,ephem)
        summary.append(info)
        for case in CASES:
            tag=f'{s}_{case}'
            with np.load(L/f'flux_{k}_{tag}.npz')as z:
                # Exclude detector failures. Keep bright or deep events.
                # Apply the robust time filter and clipping later.
                ix,n,avg=combine(t,dt,z['keep'])
                v=dict(t=avg(t[:,0]),offset=ix.astype(np.int32),nn=n.astype('i1'),dt=np.array(dt),
                       diff=(avg(t[:,1]-t[:,0])*86400.).astype('f4'),a=avg(z['y']).astype('f4'),
                       err=np.sqrt(avg(z['err']**2)/n[:,None]).astype('f4'),p=avg(z['p']).astype('f4'),
                       flux=z['fr'],cov=z['cov'])
                assert all(np.isfinite(y).all() for y in v.values())
                assert n.sum()==sum(z['keep'])and np.all(np.diff(v['t'])>0.)
                stats.append(dict(key=k,sector=s,case=case,total=len(t),valid=n.sum(),groups=len(ix),
                             first=v['t'][0],last=v['t'][-1],max_count=n.max(),effective_s=np.median(n)*dt*86400.))
                data.update({tag+'_'+x:y for x,y in v.items()})
    f=B/f'{k}.npz';np.savez_compressed(f,**data)
    for case in CASES:
        np.savez_compressed(B/f'{k}_{case}.npz',**{a:b for a,b in data.items()if '_'+case+'_'in a})
    save(U/f'{k}_timing.csv',summary);save(U/f'{k}_bins.csv',stats)
    print(k,f.stat().st_size,sum(r['groups']for r in stats if r['case']=='full'),flush=True)
if __name__=='__main__':
    orbit=ephemeris()
    for k in sys.argv[1:]or ['w23','w30','w33']:release(k,orbit)
