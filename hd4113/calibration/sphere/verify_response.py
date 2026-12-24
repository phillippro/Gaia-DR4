"""Validate linear superposition against detector-frame injections in registered cubes."""
import argparse
import json
import numpy as np
from scipy.ndimage import map_coordinates,spline_filter
from archive import OUT
from matched import Filter, RED, fit_stamps,sky,load,grid,spatial,stamps,to_sky

def replica(f,q):
    # Translate the tapered, measured PSF independently onto each finite grid.
    # Detector coordinates computed directly from PA, independently of f.rotate.
    sep=np.linalg.norm(q)
    pa=np.arctan2(-q[0],q[1])
    phi=pa-np.deg2rad(f.ang)
    xx=f.l-sep*np.sin(phi);yy=f.l+sep*np.cos(phi)
    fake=np.zeros_like(f.coeffs)
    coeff=spline_filter(f.p)
    l=len(f.p)//2
    x,y,*_=grid(l)
    for i,(cx,cy) in enumerate(zip(xx,yy)):
        a=int(round(cx));b=int(round(cy))
        fake[i,b+y,a+x]=map_coordinates(coeff,[l+y+b-cy,l+x+a-cx],order=3,prefilter=False)
    return fake

def check(name):
    path=OUT/'outputs'/(name+'.npz')
    ans=json.loads((RED/(name+'_base.json')).read_text())
    f=Filter(path)
    native=f.coeffs.copy()
    src=to_sky(np.array(ans['en_mas']))/f.scale
    flux=ans['amp']
    d=load(path)[0][f.use]
    logs=[]
    # One subtraction on the companion, two blind additions at blank PAs.
    for k,angle in enumerate([ans['angle_deg'],ans['control_pa'][11],ans['control_pa'][-17]]):
        q=sky(np.linalg.norm(src),angle)
        f.coeffs=native
        original,offset,t,wt=stamps(f,q[None,:])
        response=f.predict(q[None,:],offset,wt)
        w=flux*(1 if k else -1)
        approx=original+w*response
        injected=d+w*replica(f,q)
        f.apply(spatial(injected,f.kernel))
        actual=f.score(q+offset,wt)
        diff=np.max(abs(actual-approx))/(flux*np.max(response))
        out=dict(angle_deg=angle,operation='add' if k else 'subtract',max_rel_difference=diff,
            center_ratio=float(actual[len(actual)//2]/(flux*np.max(response))))
        if k:
            fit=fit_stamps(actual,t)[0,:2]
            forecast=fit_stamps(approx,t)[0,:2]
            out['shift_mas']=to_sky(fit*f.scale).tolist()
            out['position_error_mas']=float(np.linalg.norm(fit-forecast)*f.scale)
        logs.append(out)
        print(name,k,'max response error %.5f central ratio %.5f coordinate difference %.4f mas'%(diff,out['center_ratio'],out.get('position_error_mas',0)),flush=True)
    (RED/(name+'_verification.json')).write_text(json.dumps(logs,indent=2)+'\n')
    return logs
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('names',nargs='+')
    for name in p.parse_args().names:check(name)
