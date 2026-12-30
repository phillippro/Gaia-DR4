"""A deliberately selected joint optimum is an existence example, never a posterior sample.

With --compute, recalculate archive curves from the native or Python VBMicrolensing library.
Default mode uses the saved curves, so no extension is needed for the published tables.
"""
import argparse
from binaries import mag,profiles
from shapes_local import pub_binary
from phot import *
from refine import gap_grid
from feasible import compact_flux,min_source

def compute(ev,nd):
    param,slope=profiles()
    t=nd.t
    grid=gap_grid(ev,1600)
    raw=mag(param,t,2.e-5)
    precise=mag(param,t,2.e-6)
    other=mag(param,t,2.e-5,native=False)
    left=param.copy()
    left[:,2]*=-1.
    left[:,3]=(-left[:,3])%(2*np.pi)
    flip=mag(left,t,2.e-5)
    # Every retained ZTF exposure is 30 s. A 5-node Gauss-Legendre average
    # tests the sensitivity to smearing, keeping the short Gaia transits instantaneous.
    j,w=np.polynomial.legendre.leggauss(5)
    assert {v['exptime'] for v in rows('reduction_forced.csv') if v['use']=='1'}=={'30'}
    exposure=np.array(precise,copy=True)
    sub=t[:ev.m,None]+15*j/86400.
    exposure[:,:ev.m]=mag(param,sub.ravel(),5.e-6).reshape(len(param),ev.m,5)@(w*.5)
    spike=mag(param[:1],grid,5.e-6)[0]
    pub=mag(pub_binary(),t,2.e-5)[0]
    display=np.unique(np.r_[np.linspace(26.,56.,3001),grid,t[(t>=26.)&(t<56.)]])
    display_A=mag(param[:1],display,2.e-5)[0]
    np.savez_compressed(DATA/'binary_checks.npz',p=param,slope=slope,t=t,raw=raw,precise=precise,other=other,
               flip=flip,exposure=exposure,grid=grid,spike=spike,pub=pub,rounded_params=pub_binary(),display=display,display_A=display_A)
def run(compute_curves=False):
    ev=Event()
    nd=Nodes(ev)
    if compute_curves:compute(ev,nd)
    with np.load(DATA/'binary_checks.npz',allow_pickle=False) as a:
        p,slope=profiles()
        assert np.allclose(nd.t,a['t'],rtol=0.,atol=2.e-10)
        assert np.array_equal(p,a['p']) or np.allclose(p,a['p'],rtol=1.e-12,atol=1.e-14)
        sed=spectrum(slope)
        flux=np.array([float(r['src_r']) for r in rows('binary_profiles.csv')])
        truth=a['precise']
        out=[]
        for key in ['raw','other','flip','exposure','precise']:
            v=a[key]
            h=nd.colored(v-1,sed)
            q,z,k=nd.stat(h,False)
            f=np.clip((z+k*ev.Y)/(q+k*k),0,1.1)
            imp=f*(z+k*ev.Y)-.5*f*f*(q+k*k)
            dr=(v-truth)*flux[:,None]*U
            for j in range(len(p)):
                out.append(dict(test=key,trial=j,max_dF_r=np.max(abs(dr[j])),
                    max_mag_diff=np.max(abs(v[j]-a['raw'][j])),src_r_ujy=f[j]*U,joint=imp[j],
                    maxobs_r_excess=(v[j,:ev.m].max()-1)*flux[j]*U,
                    Y_fixed=ev.Y-k[j]*flux[j],profile_flux_input=flux[j]*U))
            print(key,'peak flux discrepancy',np.max(abs(dr)), 'profile lnL gain',imp[0],flush=True)
        write('binary_numerics.csv',out)
        w=a['grid']
        r=(a['spike']-1.)*flux[0]*U
        obs=(truth[0,:ev.m]-1)*flux[0]*U
        imax=int(np.argmax(r))
        width=np.exp(p[0,4]+p[0,5])
        mnr=min_source(flux[0]*U,1.e48)
        val=dict(grid_n=len(r),left=w[0],right=w[-1],t_peak=w[imax],peak_r_excess=r[imax],
              largest_epoch_excess=obs.max(),ratio=r.max()/obs.max(),ratio_161=r[::10].max()/obs.max(),
              ratio_81=r[::20].max()/obs.max(),ratio_41=r[::40].max()/obs.max(),
              crossing_days=width,R_min_cm=mnr,speed_min_kms=mnr*(1+Z)/(width*86400.e5),
              allowed_flux_v300=compact_flux(width*86400.*3.e7/(1+Z),1.e48))
        print(val)
        write('gap_example.csv',[val])
        write('gap_trace.csv',[dict(day=t,r_excess=f) for t,f in zip(w,r)])
        assert abs(val['ratio_161']/val['ratio']-1.)<.01
        assert max(v['max_mag_diff'] for v in out if v['test'] in ('other','flip'))<.002
        assert max(v['max_dF_r'] for v in out if v['test']=='exposure')<.1
        tt=a['display']
        yy=(a['display_A']-1.)*flux[0]*U
        print('largest over display range',tt[yy.argmax()],yy.max(),flush=True)
        write('profile_window.csv',[dict(day=t,r_excess=f,ztf=int(t in nd.t[:ev.m])) for t,f in zip(tt,yy)])
        return val
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--compute',action='store_true')
    run(p.parse_args().compute)
