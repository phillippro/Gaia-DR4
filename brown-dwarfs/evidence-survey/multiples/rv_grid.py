"""Compress Gaia DR4 RVS epoch spectra into continuum-projected shift statistics.
Read the archived XML with the same masks and external templates as companion-data.
Never combine the Gaia epoch RVs with these spectra.
"""
from pathlib import Path
import os,sys,hashlib,csv
import numpy as np
D=Path(__file__).resolve().parent
BASE=D.parents[1]/'companion-data'
def csvsave(name,rows):
    with open(D/(name+'.csv'),'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def capture():
    os.chdir(BASE);sys.path.insert(0,str(BASE))
    import gaia_spectra as g
    x=g.WL
    grid=np.arange(-144.,144.1,.25)
    X=np.polynomial.legendre.legvander((x-858.)/12.,4)
    meta=[];report=[];specl=[];predict=[]
    for c,sid in zip('ABT',(g.A,g.B,g.BRIGHT)):
        d,y,w=g.science(sid)
        path=Path('raw/spec_'+sid+'.xml')
        i=d.use.values;d=d[i];w=w[i];y=y[i]
        ident=dict(star=c,source=sid)
        day=d.obs_time_rv.values-g.EPOCH
        q={k:d[k].to_numpy() for k in ['deblended_ccds','rv_validity_flag','pixel_snr','combined_ccds']}
        specl+=d.to_dict(orient='records')
        for k,(label,P,e,v,K) in enumerate(g.predictions(sid,day)):
            q['v%d'%k]=v
            predict.append(dict(**ident,k=k,name=label,P=P,e=e,K=K))
        for key in g.STD:
            fn,z=g.template(key)
            tp=Path('raw/std_'+key+'.xml')
            mask=(w>0)
            m={'data':w}
            if key=='gj406' and c!='T':
                m['flat']=mask/d.med_error.values[:,None]**2
                m['middle']=w*((x>849.)&(x<867.))[None]
            sp=fn(grid)
            for b,weight in m.items():
                l=np.einsum('pi,np->nip',X,weight)
                a=np.linalg.pinv(l@X)
                # Eliminate the five nuisance continuum coefficients at every epoch.
                wy=(y-np.einsum('nkp,np->nk',a@l,y)@X.T)*weight
                proj=(l.reshape(-1,len(x))@sp.T).reshape(len(y),5,len(sp))
                xy=wy@sp.T
                xx=weight@(sp*sp).T-np.einsum('nkv,nkv->nv',a@proj,proj)
                assert np.min(xx)>0 and np.isfinite(xy).all()
                name='%s_%s_%s'%(c,key,b)
                out=D/'spec'/('grid_'+name+'.npz')
                out.parent.mkdir(exist_ok=True)
                np.savez_compressed(out,t=day,grid=grid,xy=xy,xx=xx,**q)
                # Reference direct projection of data and shifted templates off grid.
                errors=[]
                for j in range(len(y)):
                    s=np.sqrt(weight[j])
                    Q=np.linalg.qr(X*s[:,None])[0]
                    yy=y[j]*s-Q@(Q.T@(y[j]*s))
                    v=np.arange(-89.94,89.7,5.37)
                    zz=fn(v)*s;zz-=zz@Q@Q.T
                    u=(v-grid[0])/.25;h=u.astype(int);f=u-h
                    interp=lambda val:sum(val[j,h+p]*fac for p,fac in
                       zip([-1,0,1,2],[-f*(f-1)*(f-2)/6,(f+1)*(f-1)*(f-2)/2,-(f+1)*f*(f-2)/2,(f+1)*f*(f-1)/6]))
                    errors.append([np.max(abs(interp(xy)-zz@yy)),np.max(abs(interp(xx)-np.square(zz).sum(1)))])
                eps=np.max(errors,axis=0)
                meta.append(dict(**ident,template=key,mask=b,N=len(day),clean=sum(q['deblended_ccds']==0),
                    target_snr=np.median(q['pixel_snr']),max_xy=eps[0],max_xx=eps[1],**z,
                    size=out.stat().st_size,grid_sha=hashlib.sha256(out.read_bytes()).hexdigest(),
                    data_sha=hashlib.sha256(path.read_bytes()).hexdigest(),template_sha=hashlib.sha256(tp.read_bytes()).hexdigest()))
                print(name,len(day),eps,flush=True)
    csvsave('spectral_info',meta);csvsave('rvs_epochs',specl);csvsave('tracks',predict)
if __name__=='__main__':capture()
