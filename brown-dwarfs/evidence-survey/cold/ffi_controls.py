"""Extract control-star channels and validate against the TESS image fit."""
from ffi_extract import *
from ffi_pack import ephemeris,C,B
from ffi_series import reader
ID={'w23':'1501956115021395200','w30':'1938530332252889088','w33':'1566378769035512064'}
def prep():
    eph=ephemeris()
    out={};stats=[]
    for key,sid in ID.items():
        for d in reader(key):
            s=d.s
            cat=[a for a in rd(OUT/f'{key}_source_map.csv')if int(a['sector'])==s and a['role']!='A2' and
                 max(abs(float(a[p])-5.)for p in ('x','y'))<7.7]
            name=f'{key}_{s}'
            with np.load(WORK/f'scene_{name}.npz')as z:
                assert len(z['pos'])==len(cat)
                stars=z['stars'];flux=z['flux'];pos=z['pos']
                coords=np.array([[r['x'],r['y']]for r in cat],float)
                assert abs(pos-coords).max()<1.e-5
            j=next(i for i,c in enumerate(stars)if cat[c]['source_id']==sid)
            assert j>=3
            with np.load(WORK/f'flux_{name}_full.npz')as v:
                R,sing,test=projector(v['H'],v['s'])
                assert max(abs((R[:3]-v['w']).ravel()))<1.e-6
                comp=v['comp'];keep=v['keep']
                y=np.c_[v['y'],comp]
                H=v['H']
            with np.load(OUT/f'{name}.npz')as z:
                t=z['time']-z['correction']
                e=z['e'].reshape(len(t),-1).astype(float)
                raw=z['y'].reshape(len(t),-1).astype(float)
                dt=float(z['dt'])
            # Check the light curves independently at raw cadence.
            verify=np.max(abs((raw-np.median(raw,axis=0))@R[:len(stars)].T-y))
            assert verify<1.e-5,verify
            sig=e**2@(R[:len(stars)].T**2)
            ids=np.flatnonzero(keep);n=d.n.astype(int);starts=np.cumsum(n)-n
            assert all(ids[starts]==d.offset) and n.sum()==len(ids)
            avg=lambda h:np.add.reduceat(h[ids],starts,axis=0)/n
            x=eph[s](t)
            for u,a in enumerate(stars):
                r=cat[a]
                ra,dec=np.deg2rad([float(r[k])for k in ('ra','dec')])
                years=(2457000.+np.median(t)-2451545.)/365.25-17.5
                ra+=np.deg2rad(float(r['pmra']or 0.)/3.6e6)*years/np.cos(dec)
                dec+=np.deg2rad(float(r['pmdec']or 0.)/3.6e6)*years
                vec=[np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]
                time=avg(t+(x@vec)/(C*86400.))
                measure=avg(y[:,u])
                er=np.sqrt(avg(sig[:,u])/n)
                if u<3:
                    assert np.allclose(d.a[:,u],measure,atol=1.e-5)
                    assert np.allclose(d.err[:,u],er,atol=1.e-5)
                    if u==1:assert max(abs(time-d.t))*86400.<1.e-5
                    continue
                lab='D'if u==j else r['source_id']
                path=name+'_'+lab
                # The period estimates for field stars never presume
                # that source positions equal the aperture target.
                out[path+'_sec']=((time-d.t)*86400.).astype('f')
                out[path+'_flux']=measure.astype('f')
                out[path+'_sigma']=er.astype('f')
                out[path+'_ref']=flux[a]
                stats.append(dict(key=key,sector=s,id=r['source_id'],label=lab,n=len(time),raw=len(t),
                    x=pos[a,0],y=pos[a,1],ref=flux[a],error=np.median(er),mad=mad(measure),singular=sing,
                    test=test,check=verify,dt=np.median((time-d.t)*86400.)))
            print(name,j,len(stars),verify,flush=True)
    save(OUT/'field_controls.csv',stats)
    np.savez_compressed(B/'controls.npz',**out)
if __name__=='__main__':prep()
