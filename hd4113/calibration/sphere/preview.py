"""Diagnostic classical ADI reductions. Detector coordinates increase left to right, south to north."""
from pathlib import Path
import json
import numpy as np
from scipy.ndimage import map_coordinates,gaussian_filter,maximum_filter
from scipy.signal import fftconvolve
import sys
from archive import OUT
def load(path):
    with np.load(path) as f:
        return f['cube'].astype(float),f['angles'],f['psf'].astype(float),json.loads(str(f['info']))
def grid(size):
    y,x=np.mgrid[-size:size+1,-size:size+1]
    return x,y,np.hypot(x,y),np.rad2deg(np.arctan2(-x,y))%360
def rot(x,y,t):
    c,s=np.cos(np.deg2rad(t)),np.sin(np.deg2rad(t))
    return c*x+s*y,c*y-s*x

def preview(path):
    cube,ang,psf,h=load(path)
    l=(cube.shape[1]-1)//2
    x,y,r,a=grid(l)
    band=h['band']
    width=h['wavelength']
    scale=h['scale']
    rho=r*scale
    mask=(rho>450)&(rho<675)
    for method in ['CADI','hp']:
        z=cube-np.median(cube,axis=0)
        if method=='hp':z-=gaussian_filter(z,(0,2.6*width,2.6*width))
        stack=[]
        for im,t in zip(z,ang):
            u,v=rot(x,y,t)
            stack.append(map_coordinates(im,[l+v,l+u],order=1,cval=np.nan))
        comb=np.median(stack,axis=0)
        q=gaussian_filter(np.nan_to_num(comb),.73*width)
        peaks=(maximum_filter(q,5)==q)&mask
        sector=mask&(a>25)&(a<55)
        y0,x0=np.unravel_index(np.where(sector,q,-np.inf).argmax(),q.shape)
        rr=rho[y0,x0]
        bg=q[(np.abs(rho-rr)<40)&~sector]
        strength=(q[y0,x0]-np.median(bg))/np.std(bg)
        print(path.stem,band,method,'rho %.1f PA %.1f ratio %.2f rank %d'%(rr,a[y0,x0],strength,(q[peaks]>q[y0,x0]).sum()+1),flush=True)
        if method=='hp':
            top=np.where(peaks)
            indices=np.argsort(-q[top])[:5]
            print(' '.join(['(%.1f, %.1f) %.2f'%(rho[i,j],a[i,j],q[i,j]) for i,j in zip(*[v[indices] for v in top])]))
            np.savez(OUT/'quick'/path.name,stack=comb,response=q)
if __name__=='__main__':
    for path in sorted((OUT/'outputs').glob('20*.npz')):
        if len(sys.argv)==1 or any(v in path.stem for v in sys.argv[1:]):
            preview(path)
