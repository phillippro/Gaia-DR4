"""Test Gaia's angular response in bright controls from the same release.

Reconstruct relative velocities on the published wavelength grid, with
a separate family of leave-one-visit-out templates per source. The
catalogue orbit, pipeline RVs and scan angles do not choose the shifts.
Use the same scans and the same velocity design for the comparison.
"""
from rv_response import observation,RV,pack,analyse,rd,save,P,H,sha
from rvs_pixel import noise,prep,design,pieces,C,W,margin
from kspectrum import pixels
from scipy.interpolate import CubicSpline
from scipy.ndimage import binary_erosion,gaussian_filter1d
from functools import lru_cache
import numpy as np
import sys
def fields(key):
    code={'S':'Single','O':'Orbital','A':'AstroSpectroSB1'}[key[0]]
    j=int(key[1:])
    nss=rd(H/(code+'.csv'))[j]
    return code,j,nss
@lru_cache(None)
def raw(f):
    return rd(H/f)
def match(key):
    code,j,nss=fields(key)
    sid=nss['source_id']
    def lookup(t,method):
        rows=raw(f'{code}_{t}_{j//10}.csv')
        return [x for r in rows if r['source_id']==sid and (x:=method(r))is not None]
    a=lookup('a',observation);b=lookup('v',RV)
    meta=dict(code=code,sub=key,origin=nss['radial_velocity_origin'],class0=nss['solution_type'],
             mag=nss['phot_g_mean_mag'],sb2flag=nss['rv_assumed_sb2'],peaks=nss['ipd_frac_multi_peak'])
    rows,ref=pack(nss,meta,a,b)
    return nss,rows,ref
def fileinfo(key):
    _,_,r=fields(key);sid=r['source_id']
    uri='https://gea.esac.esa.int/data-server/data?ID='+sid+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_SPECTRUM_RVS&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
    path=H/f'epoch_{key}.vot'
    return dict(key=key,source_id=sid,url=uri,file=path.name,size=path.stat().st_size,sha256=sha(path))
class Local:
    def __init__(self,key):
        self.meta=fileinfo(key)
        t,y,e,m,n,s,snr,g,a=pixels(self.meta['source_id'],H/self.meta['file'])
        assert len(set(map(str,t['transit_id'])))==len(t)
        self.t=np.array(t['obs_time_rv'][a],float)
        self.ids=np.array(list(map(str,t['transit_id'][a])))
        y=y[a];e=e[a];m=m[a]
        assert len(y)>=12
        self.s,self.rho=noise('main',prep(y,e,m))
        self.ks=np.flatnonzero(m.all(0))
        self.w=W[self.ks]
        self.mask=binary_erosion(m.all(0),iterations=7)
        assert self.mask.sum()>550
        self.y=y[:,self.ks].astype(float)
        self.meta.update(visits=len(t),used=len(y),snr=np.median(snr[a]),pixels=sum(self.mask),rho=self.rho)
    def solve(self,kind,add=0.,niter=4):
        w=self.w
        y=self.y
        shift=np.sin(np.arange(len(y))*2.077+.4)*add
        ivar=self.s**-2
        weight=ivar[:,None]
        center=lambda v:v-(v@ivar)/ivar.sum()
        def regrid(Y,vec,reverse=False):
            op=w[None]*(1.+vec[:,None]/C) if not reverse else w[None]/(1.+vec[:,None]/C)
            return np.stack([CubicSpline(w,r)(x)for x,r in zip(op,Y)])
        if add:y=regrid(y,shift,True)
        v=np.zeros(len(y))
        configs=[]
        for j,r in enumerate(y):
            mask=kind if kind in ('core','metal')else 'all'
            full=np.ones(len(W));full[self.ks]=r
            use=pieces(mask)[0]&self.mask
            ix=np.flatnonzero(use)
            # Compute the whitened, continuum-projected data once.
            rho=np.r_[0.,self.rho*(np.diff(ix)==1)]
            f=1./(self.s[j]*np.sqrt(1.-rho*rho))
            def white(a,b=rho,c=f):return (a-np.roll(a,1,axis=-1)*b)*c
            b=np.polynomial.legendre.legvander((W[use]-858.)/12.,4).T
            q=np.linalg.qr(white(b).T)[0]
            z=white(full[use]);z-=q@(q.T@z)
            configs.append((use,white,q,z,full))
        check=0.;v0=None
        for k in range(niter):
            d=regrid(y,v)
            h=(d*weight).sum(0)
            ref=(h-d*weight)/(weight.sum()-weight)
            if kind=='smooth':ref=gaussian_filter1d(ref,.6,axis=1)
            vel=[];sig=[];bounds=[];asym=[]
            for j,row in enumerate(ref):
                use,white,q,z,full=configs[j]
                g=CubicSpline(w,row)
                def evaluate(V):
                    x=white(g(W[use][None]/(1.+V[:,None]/C))-1.)
                    nrm=np.sum(x*x,axis=1)-np.sum((x@q)**2,axis=1)
                    return margin(x@z,np.maximum(0.,nrm))
                if j==0 and k==0:
                    a,b=design(full,use,self.s[j],self.rho,'all')
                    trial=np.array([-9.,-1.,2.,14.])
                    values=g(W[None]/(1.+trial[:,None]/C))-1.
                    check=max(abs(margin(*b(values))-evaluate(trial)))
                    assert check<.00001
                # A broad grid on the coadd first, then a short bracket.
                u=np.arange(-44.,44.1,2.)if k==0 else (v[j]+np.arange(-7.,7.1,1.))
                t=evaluate(u)
                x=u[t.argmax()]
                step=.2
                for rep in range(3):
                    # Estimate the maximum and curvature directly. No
                    # discretization of sub-pixel shifts in the solution.
                    f=evaluate(x+np.array([-step,0.,step]))
                    a=(2.*f[1]-f[0]-f[2])/step**2
                    if a<=0.:break
                    dx=(f[2]-f[0])/(2.*step*a)
                    x+=np.clip(dx,-1.9,1.9)
                    if abs(dx)<1.e-5:break
                # Poor local curvature can occur with weak lines or at
                # a velocity boundary. Search more finely around the
                # grid maximum. A boundary fit flags the source/mask
                # even if it occurs only in a signed injection.
                edge=abs(x)>39.
                if a<=0. or abs(dx)>.06:
                    fine=u[t.argmax()]+np.arange(-4.,4.01,.05)
                    y0=evaluate(fine)
                    p=np.argmax(y0)
                    x=fine[p]
                    if p in [0,len(fine)-1]:
                        edge=True;dx=0.;a=1.e-4
                    else:
                        a=(2.*y0[p]-y0[p-1]-y0[p+1])/.05**2
                        if a<=0.:edge=True;a=1.e-4
                        dx=(y0[p+1]-y0[p-1])/(.1*a);x+=dx
                vel.append(x);sig.append(a**-.5);bounds.append(float(edge or abs(x)>39.))
                asym.append(abs(dx))
            v=center(np.asarray(vel))
            if v0 is None:v0=v.copy()
        return v,np.array(sig),v0,center(shift),check,np.max(asym),np.max(bounds)
def fit(key,options):
    g=Local(key)
    for mode in options:
        out=H/f'local_{key}_{mode}.csv'
        v,s,initial,_,check,step,edge=g.solve(mode)
        a,_,_,x,_,_,ea=g.solve(mode,.75)
        b,_,_,_,_,_,eb=g.solve(mode,-.75)
        edge=max(edge,ea,eb)
        adjust=.5*(a-b)
        slope=adjust@x/(x@x)
        info=dict(**g.meta,mask=mode,check=check,step=step,edge=edge,response=slope,rms=np.std(adjust-x),
                  first=np.std(v-initial),formal=np.median(s),spread=np.std(v))
        table=[dict(**info,tid=tid,t=g.t[j],velocity=v[j],error=s[j],initial=initial[j],added=x[j],returned=adjust[j])for j,tid in enumerate(g.ids)]
        save(out,table)
        print(key,mode,len(v),sum(g.mask),*[round(z,4)for z in [slope,info['rms'],info['spread'],step,edge]],flush=True)
def compare(keys,options):
    results=[];series=[];files=[]
    for key in keys:
        nss,rows,b=match(key)
        for mode in options:
            q=rd(H/f'local_{key}_{mode}.csv')
            files.append({k:v for k,v in q[0].items()if k not in ('tid','t','velocity','error','initial','added','returned')})
            z={r['tid']:r for r in q}
            assert len(z)==len(q)
            p=[r for r in rows if r['tid']in z]
            assert max(abs(r['vday']-float(z[r['tid']]['t']))for r in p)<1.e-5
            for method in ['pixels','first','pipeline','difference']:
                def datum(r):
                    l=z[r['tid']]
                    v,e=float(l['velocity']),float(l['error'])
                    if method=='first':v=float(l['initial'])
                    if method=='pipeline':v=r['rv']
                    if method=='difference':v-=r['rv']
                    return v,e
                g,s=analyse(nss,p,b,method,{r['tid']:datum(r)for r in p})
                results.extend(dict(mask=mode,**r)for r in g)
                series.extend(dict(mask=mode,**r)for r in s)
                if mode=='all':
                    show=next(r for r in g if r['mode']=='full')
                    print(key,method,len(p),*[round(show[k],4)for k in ['estimate','error','vrms','max_h']],flush=True)
    for name,table in [('calibration',results),('calseries',series),('calfile',files)]:save(H/(name+'.csv'),table)
if __name__=='__main__':
    cmd,ids,types=sys.argv[1:4]
    if cmd=='fit':
        for key in ids.split(','):fit(key,types.split(','))
    if cmd=='check':compare(ids.split(','),types.split(','))
