"""A detector and cadence control for ZTF, using raw exposure midtimes.

These simple geocentric harmonics trace phase, not absolute sky brightness.
No access to the target magnitudes is needed for the template.
"""
from ground_data import *
def calculate():
    visits={};stars={}
    z=np.load(U/'pack/ground.npz')
    for r in rd(U/'ground_sources.csv'):
        k=r['key']+r['site']
        if not int(r['n']):continue
        ids=set(z[k+'_expid'])
        q=src(k[:3],k[-1])
        ra,dec=np.deg2rad([float(q[i])for i in ('ra','dec')])
        stars[k]=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
        for d in rd(A/r['file']):
            i=int(d['expid'])
            if i not in ids:continue
            t=float(d['mjd'])+.5*float(d['exptime'])/86400.
            assert abs(visits.setdefault(i,t)-t)<1.e-8
    ix=np.array(sorted(visits))
    mjd=np.array([visits[k]for k in ix])
    t=Time(mjd,format='mjd',scale='utc')
    get=lambda k:get_body_barycentric(k,t).xyz.to_value(u.km)
    pos=get('earth')
    def unit(a):return a/np.linalg.norm(a,axis=0)
    sun=unit(get('sun')-pos);moon=unit(get('moon')-pos)
    e=np.deg2rad(23.4392911)
    def lon(x):return np.arctan2(x[2]*np.sin(e)+x[1]*np.cos(e),x[0])
    phase=np.unwrap(lon(moon)-lon(sun))
    # Check the cycle count using actual, sparsely spaced epochs.
    dl=lon(moon)-lon(sun)
    period=np.polyfit(mjd,np.unwrap(dl-2.*np.pi*mjd/29.53)/(2.*np.pi)+mjd/29.53,1)
    print(len(t),1./period[0],1./(1.-period[0]),flush=True)
    d={};r=[]
    for k,dir0 in stars.items():
        i=np.searchsorted(ix,z[k+'_expid'])
        assert np.all(ix[i]==z[k+'_expid'])
        light=.5*(1.-(sun[:,i]*moon[:,i]).sum(axis=0))
        near=moon[:,i].T@dir0
        v=np.c_[mjd[i],np.angle(np.exp(1j*dl[i])),light,near]
        d[k]=v
        assert (np.diff(v[:,0])>0.).all()
        r.append(dict(key=k[:3],site=k[3],n=len(i),unique=len(ix),min_utc=mjd[i].min(),max_utc=mjd[i].max(),
                 month=1./period[0],beat=1./(1.-period[0]),light=np.mean(light),nearest=np.rad2deg(np.arccos(max(near)))))
    np.savez_compressed(U/'pack/lunar.npz',**d)
    save(U/'lunar.csv',r)
if __name__=='__main__':calculate()
