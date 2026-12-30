"""Two checks of the proposed spectral resolution, without a precision guarantee."""
from common import *
import numpy as np
UAS=np.deg2rad(1./3.6e9)
LAM=2.2e-6
def check():
    dates=read(O/'hd_visits.csv')
    baselines=read(O/'hd_uv.csv')
    out=[]
    for q in baselines:
        r=only(dates,plan=q['plan'],visit=q['visit'])
        uv=np.array([[float(q[s+n])for s in ['u','v']]for n in ['12','13','14','23','24','34']])
        bmin=np.linalg.svd(uv,compute_uv=False)[-1]
        for k,eps in [('B',60),('c',100)]:
            # Phase wraps counted at the full object separation, not the small
            # offset between nominal and aimed fibre positions.
            xy=np.array([float(r[k+v]) for v in ['_east','_north']])*1000.*UAS
            opd=uv@xy
            nch=opd/LAM
            # Rectangular channels and a zero differential delay centre.
            coh=np.abs(np.sinc(nch/500.))
            dphi=2*np.pi*bmin*eps*UAS/LAM
            out.append(dict(plan=q['plan'],visit=q['visit'],dt_h=q['dt_h'],body=k,eps_uas=eps,
                max_path_um=fmt(max(abs(opd))*1.e6,2),min_coherence=fmt(np.min(coh),4),
                phase_req_deg=fmt(np.rad2deg(dphi),3),weak_svd_m=fmt(bmin,2)))
    save(O/'hd_coherence.csv',out)
    for tag in ['short','paired']:
        for k in 'Bc':
            z=[r for r in out if r['plan']==tag and r['body']==k]
            print(tag,k,*[min(float(r[v])for r in z)for v in ['min_coherence','phase_req_deg','weak_svd_m']])
if __name__=='__main__':check()
