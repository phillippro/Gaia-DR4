"""Gaia photometric templates for the resolved J1316 A image test.

Infer fractional modulations, without treating the published fluxes as
an independent likelihood on the same underlying CCD window samples.
"""
from select_list import *
import numpy as np,sys
from scipy.optimize import minimize_scalar
N=P/'windows'
S=2.*np.pi
def mad(y):return 1.4826*np.median(abs(y-np.median(y)))
def fit(X,y,e,ok):
    w=ok.astype(float)
    for i in range(7):
        A=X.T*w
        inv=np.linalg.inv(A@X)
        z=inv@(A@y)
        r=y-X@z
        s=np.hypot(e,max(.001,mad(r[ok])))
        w=(ok/s**2)*np.minimum(1.,2.8*s/np.maximum(1.e-15,abs(r)))
    return z,r,inv
def main():
    data=[r for r in rd(P/'input/epoch_flux.csv')if r['key']=='w33'and r['body']=='A']
    d={int(r['transit']):r for r in data}
    assert len(data)==len(d)==102
    spec=next(v for v in rd(D/'rotation_modulation.csv')if v['source_id']==d[next(iter(d))]['source'])
    per=float(spec['best_rotation_period'])
    assert abs(per-1.03011357534044)<1.e-9
    raw=rd(N/'a33_images.csv')
    theta={};days={}
    for x in raw:
        if int(x['imageflag']):continue
        i=int(x['tid'])
        theta.setdefault(i,[]).append(np.deg2rad(float(x['image_angle'])))
        days.setdefault(i,[]).append((float(x['time'])+float(x['bary']))/8.64e13)
    ids=sorted(theta)
    assert len(ids)==97
    get=lambda k:np.array([float(d[j][k] or 'nan')for j in ids])
    day=get('g_obs_time')
    td=day-7.5*365.25
    dt=np.array([np.mean(days[j])for j in ids])-day
    assert max(abs(dt))*86400.<12.
    t=(day-day.mean())/1000.
    h=np.array([np.angle(np.mean(np.exp(1j*np.array(theta[j]))))for j in ids])
    base=np.c_[np.ones(len(ids)),t]
    angle=np.column_stack([func(m*h)for m in (2.,4.,6.)for func in (np.sin,np.cos)])
    Z=np.c_[base,angle]
    out=[];model=[];opt=[]
    def har(p,n):
        return np.column_stack([g(S*td*k/p)for k in range(1,n+1)for g in (np.sin,np.cos)])
    for band in ('g','bp','rp'):
        y=get(band+'_flux');e=get(band+'_flux_error')
        good=np.isfinite(y+e)&(y>0.)&(e>0.)
        med=np.median(y[good])
        y=np.where(good,y/med-1.,0.)
        e=np.where(good,e/med,1.)
        for key,X,n,p in [('rot',Z,1,per),('two',Z,2,per),('raw',base,1,per),
                         ('fast',Z,1,.26681877991595/(1.-1.550519768e-8)),
                         ('aperture',Z,1,1.0302603352086/(1.-1.550519768e-8))]:
            T=har(p,n);A=np.c_[X,T]
            b,r,V=fit(A,y,e,good);b0,r0,_=fit(X,y,e,good)
            j=X.shape[1];v=T@b[j:]
            hold=np.zeros(len(ids));cross=np.zeros(len(ids))
            for h0 in range(5):
                pick=(np.arange(len(ids))*5//len(ids))==h0
                u,_,_=fit(A,y,e,good&~pick)
                hold[pick]=T[pick]@u[j:]
                cross[pick]=y[pick]-A[pick]@u
            # Hold out the entire local group (visits less than 3 days
            # away), including the measured rotation and the scan angles.
            leave=[]
            for q in range(len(ids)):
                u,_,_=fit(A,y,e,good&(abs(td-td[q])>3.))
                leave.append(T[q]@u[j:])
            loss=lambda r:np.sum(np.minimum(.04,abs(r[good]))**2)
            amp=np.linalg.norm(b[j:j+2]);direction=b[j:j+2]/amp
            err=np.sqrt(direction@V[j:j+2,j:j+2]@direction)
            out.append(dict(band=band,model=key,n=sum(good),period=p,median=med,amplitude=amp,se=err,cos=b[j+1],sin=b[j],
               phase_max=np.arctan2(b[j],b[j+1])/S,baseline=mad(y[good]),s0=mad(r0[good]),s1=mad(r[good]),cv=mad(cross[good]),
               rel_gain=1.-loss(r)/loss(r0),loocv=np.corrcoef(leave,v)[0,1],hold=np.corrcoef(hold,v)[0,1]))
            if band!='g':continue
            assert good.all()
            model.append((key,v.copy()))
            if key=='rot':
                model.extend([('leave',np.array(leave)),('blocks',hold),('g',y),
                              ('corr',y-X@b[:j]),('scatter',r)])
                for shift in (.125,.25,.5,.75):
                    model.append(('phase'+str(round(shift*1000)),np.sin(S*(td/per+shift))*b[j]+np.cos(S*(td/per+shift))*b[j+1]))
                weight=1./np.hypot(e,mad(r))**2
                weight*=np.minimum(1.,3.*mad(r)/np.maximum(abs(r),1.e-7))
                def cost(f):
                    B=np.c_[X,har(1./f,1)]
                    m=np.linalg.solve((B.T*weight)@B,(B.T*weight)@y)
                    return weight@((y-B@m)**2)
                for i in range(-2,3):
                    L=(1./per+(i-.5)/np.ptp(td),1./per+(i+.5)/np.ptp(td))
                    best=minimize_scalar(cost,bounds=L,method='bounded',options=dict(xatol=1.e-10))
                    opt.append(dict(mode=i,period=1./best.x,chi=best.fun,published=cost(1./per)))
    rows=[dict(tid=i,day=day[j],ang=h[j],gflux=d[i]['g_flux'],**{k:v[j]for k,v in model})for j,i in enumerate(ids)]
    save(N/'rotation_index.csv',rows);save(N/'rotation_amplitude.csv',out);save(N/'rotation_fine.csv',opt)
    for r in out[:3]:print(r)
if __name__=='__main__':main()
