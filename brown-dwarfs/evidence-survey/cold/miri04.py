"""Independent infrared check on NLTT 1011. Measure both objects in detector space.

Products that put B in the LRS slit are kept as diagnostics. Reference-star
transforms exclude A, B. The separate distortion solution is from Libralato
et al. 2024 (doi:10.1088/1538-3873/ad2551). All stored centroids are zero-based.
"""
from field import *
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates,spline_filter,gaussian_filter
from scipy.optimize import least_squares
from pathlib import Path
files=['jw03670021001_02101_00001_mirimage_cal.fits','jw03670036001_04102_00001_mirimage_cal.fits']
start=[[[905.,379.],[411.,286.]],[[818.,290.],[317.,301.]]]
AID='380379384821117952';BID='380379453539222784'
origin=get_origins()[AID]
def tpos(f,cat):
    hdr=f[0].header;mjd=hdr.get('MJD-AVG',f['SCI'].header.get('MJD-AVG'))
    t=Time(mjd,format='mjd',scale='utc')
    dt=t.tcb.jd-(2455197.5+7.5*365.25)
    obs=get_body_barycentric('earth',t,ephemeris='builtin').xyz.to_value(u.au)
    par=-(origin@obs)[:2]
    gd=rd(F/'w04_ref.csv')
    for g in gd:
        mag=float(g['phot_g_mean_mag'])
        if not g['parallax'] or not g['pmra']:continue
        ra,de=float(g['ra']),float(g['dec'])
        v=frame(ra,de)[:2]@origin[:2].T
        pos=project(origin,ra,de)+np.array([float(g['pmra']),float(g['pmdec'])])@v*(dt/365.25)+par*float(g['parallax'])
        cat[g['source_id']]=(pos,mag,g)
    return [mjd,dt,*par]
def xyz(q):
    return q.reshape(-1,2)
class Data:
    def __init__(self,f,idx,gdc,psf):
        self.num=idx;self.w=WCS(f['SCI'].header,naxis=2)
        self.h=f[0].header.copy();self.img=f['SCI'].data.astype(float)
        self.err=f['ERR'].data.astype(float);self.q=f['DQ'].data.copy()
        self.cat={};self.date=tpos(f,self.cat)
        self.gdc=gdc
        self.psf=psf.reshape(3,3,101,101)
        self.platescale=110.40550*self.h['VA_SCALE'] if 'VA_SCALE' in self.h else 110.40550*f['SCI'].header['VA_SCALE']
        self.slit=bool(idx)
    def sky(self,uv):
        a,b=self.w.all_pix2world(xyz(uv),0).T
        return project(origin,a,b)
    def corrected(self,uv):
        # The maps store corrected one-based x,y at the pixel centres.
        # Interpolate on zero-based array indices. The origin cancels.
        return np.column_stack([map_coordinates(g,xyz(uv)[:,::-1].T,order=1) for g in self.gdc])
    def profile(self,uv):
        u,v=uv+1.
        def weights(v,pos):
            return np.array([np.interp(v,pos,z) for z in np.eye(3)])
        a=weights(u,[0,358,1032]);b=weights(v,[0,512,1024])
        z=np.einsum('i,j,ijkl->kl',b,a,self.psf)
        return spline_filter(z*(16./z.sum()),order=3)
    def centre(self,loc,rmin=0.,rmax=5.7,cut=.05,ann=False):
        loc=np.array(loc,float)
        u,v=loc.round().astype(int);n=int(np.ceil(rmax))+1
        if u<n or u>=1032-n or v<n or v>=1024-n:return
        sl=np.s_[v-n:v+n+1,u-n:u+n+1]
        D=self.img[sl];E=self.err[sl];flag=self.q[sl]
        b,a=np.mgrid[v-n:v+n+1,u-n:u+n+1]
        r=np.hypot(a-loc[0],b-loc[1])
        ok=np.isfinite(D)&np.isfinite(E)&(E>0.)&(flag==0)
        if self.slit and u<345:ok|=np.isfinite(D)&(flag==512)&(E>0.)
        keep=(r>=rmin)&(r<=rmax)&ok
        if keep.sum()<30:return
        if ann:
            # Remove pixels with unmatched opposing partners at the nominal centre.
            keep&=keep[::-1,::-1]
        Z=self.profile(loc)
        x,y,d,e=a[keep],b[keep],D[keep],E[keep]
        if len(d)<30:return
        def fun(q):
            t=map_coordinates(Z,[(y-q[1])*4.+50.,(x-q[0])*4.+50.],order=3,prefilter=False)
            return np.c_[t,np.ones(len(t)),x-u,y-v]
        scale=np.hypot(e,cut*np.abs(d-np.median(d)))
        A=fun(loc);z=np.linalg.lstsq(A/scale[:,None],d/scale,rcond=None)[0]
        if z[0]<=0:return
        def residual(q):return (d-fun(q[:2])@q[2:])/scale
        r=least_squares(residual,np.r_[loc,z],x_scale='jac',loss='soft_l1',f_scale=2.8,max_nfev=130,
            bounds=(np.r_[loc-2.5,0.,np.full(3,-np.inf)],np.r_[loc+2.5,np.full(4,np.inf)]))
        if not r.success or min(np.linalg.svd(r.jac,compute_uv=False))<1.e-9:return
        var=np.linalg.inv(r.jac.T@r.jac)
        err=np.sqrt(np.diag(var))*max(1.,np.median(abs(r.fun))/.67449)
        x0,y0,flu=r.x[:3]
        sky=self.sky(r.x[:2])[0]
        return dict(date=self.num,rmin=rmin,rmax=rmax,cut=cut,ann=int(ann),x=x0,y=y0,east=sky[0],north=sky[1],dx=err[0],
            dy=err[1],cxy=var[0,1]/np.sqrt(var[0,0]*var[1,1]),n=len(d),snr=flu/err[2],flux=flu,rms=np.std(r.fun))
    def solve(self):
        g=np.array(np.meshgrid(np.arange(378,982,30),np.arange(55,975,30))).reshape(2,-1).T
        g=g[(g[:,1]>370)|(g[:,0]>416)|(g[:,1]<216)]
        x=self.corrected(g);y=self.sky(g)
        a,b=x-x.mean(0),y-y.mean(0)
        U,s,V=np.linalg.svd(a.T@b)
        self.rot=U@V
        self.aff=np.linalg.lstsq(a,b,rcond=None)[0]
        assert np.linalg.det(self.rot)<0.
        resid=b-self.platescale*a@self.rot
        print(self.num,'scale',self.platescale,self.aff,'rms/p95',resid.std(0),np.percentile(np.linalg.norm(resid,axis=1),95),flush=True)
    def trial(self):
        self.solve()
        ref=[]
        for t,(u,v) in enumerate(start[self.num]):
            opts=([(ri,ro,l,z)for ri in (3.,4.,5.,6.)for ro in (8.0,10.5)for l in (.03,.10)for z in (False,True)]if t==0 else 
                   [(ri,ro,l,False)for ri in (0.,1.)for ro in (3.6,5.,6.5)for l in (.02,.07)])
            for ri,ro,l,z in opts:
                m=self.centre((u,v),ri,ro,l,z)
                if m:
                    m['body']='AB'[t];ref.append(m)
            s=[q for q in ref if q['body']=='AB'[t]]
            a=np.array([[r[k]for k in ('x','y','dx','dy','snr','rms')]for r in s])
            print('AB'[t],len(s),np.median(a,axis=0),np.ptp(a,axis=0)[:2],flush=True)
        def point(body):
            return np.median([[r['x'],r['y']]for r in ref if r['body']==body],axis=0)
        ab=np.stack([point('A'),point('B')])
        sip=self.sky(ab);raw=self.corrected(ab)
        delta=sip[1]-sip[0]
        vl=np.diff(raw,axis=0)[0]
        print('AB',ab,delta,np.linalg.norm(delta),vl@self.rot*self.platescale,np.linalg.norm(vl)*self.platescale,vl@self.aff,flush=True)
        # Start reference-star identification from the approximate pointing.
        # Only positions of independent stars enter the fitted plate.
        offset=sip[0]-self.cat[AID][0];print('zero',offset,flush=True)
        field=[]
        for sid,(p,mag,r) in self.cat.items():
            if sid in (AID,BID) or np.linalg.norm(p)>150000.:continue
            goal=p+offset
            xy=ab[0]+((goal-sip[0])@self.rot.T)/self.platescale
            if not 330.<xy[0]<1060 or not -20.<xy[1]<1044:continue
            for it in range(5):xy+=(goal-self.sky(xy)[0])@self.rot.T/self.platescale
            if not 364.<xy[0]<1018 or not 14.<xy[1]<1010:continue
            w=self.centre(xy,0.,5.,.04)
            if not w:continue
            w.update(sid=sid,G=mag,ruwe=r['ruwe'],e0=p[0],n0=p[1],misx=w['x']-xy[0],misy=w['y']-xy[1])
            print(sid,round(mag,2),np.round(xy,1),*[round(w[j],3)for j in ('misx','misy','dx','dy','snr')],flush=True)
            field.append(w)
        res=dict(date=self.num,mjd=self.date[0],t=self.date[1],pfE=self.date[2],pfN=self.date[3],plate=self.platescale,
          sip_e=delta[0],sip_n=delta[1],gdc_e=(vl@self.rot)[0]*self.platescale,gdc_n=(vl@self.rot)[1]*self.platescale,
          aff_e=(vl@self.aff)[0],aff_n=(vl@self.aff)[1],sep=np.linalg.norm(vl)*self.platescale)
        return ref,field,res
def main(path):
    cent=[];field=[];checks=[]
    with fits.open(path/'STDGDC_MIRI_F1000W.fits',memmap=False)as h:
        gdc=[h[i].data.astype(float)for i in (1,2)]
    ps=fits.getdata(path/'STDPSF_MIRI_F1000W.fits').astype(float)
    for j,name in enumerate(files):
        with fits.open(path/name,memmap=False)as f:
            C=Data(f,j,gdc,ps)
            a,b,r=C.trial()
            cent.extend(a);field.extend(b);checks.append(r)
    save(OUT/'miri_centres.csv',cent);save(OUT/'miri_field.csv',field);save(OUT/'miri_positions.csv',checks)
if __name__=='__main__':main(Path(sys.argv[1]))
