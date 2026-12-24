"""Generate source-centred, subpixel H2 map panels from the fitted linear filters."""
import json
import numpy as np
from matched import Filter,OUT,RED
from pathlib import Path
def stamp(name):
    data=json.loads((RED/(name+'_base.json')).read_text())
    f=Filter(OUT/'outputs'/(name+'.npz'))
    xy=np.array(data['en_mas'])
    center=np.round(xy/10.)*10.
    s=4*32+1
    u,v=np.meshgrid(np.linspace(-80.,80.,s),np.linspace(-80.,80.,s))
    coords=np.stack((u+center[0],v+center[1]),axis=-1)*[-1.,1.]/f.scale
    # Hold the local fit's time mask fixed across the stamp.
    weights=f.weights(xy*[-1.,1.]/f.scale)
    score=f.score(coords,weights)/(data['amp']*data['throughput'])
    M=np.unravel_index(score.argmax(),score.shape)
    peak=np.array([u[M],v[M]])+center
    print(name,peak,xy,np.linalg.norm(peak-xy),flush=True)
    assert np.linalg.norm(peak-xy)<1.5
    np.savez(RED/(name+'_stamp.npz'),east=u+center[0],north=v+center[1],response=score)
if __name__=='__main__':
    for n in ['2016-07-20_0','2018-07-30_0','2018-07-31_0','2019-10-18_0']:stamp(n)
