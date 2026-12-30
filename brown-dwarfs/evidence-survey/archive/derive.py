"""Cross-checked local centroids for sensitivity tests. No data used as catalogue astrometry."""
from rolls import *
import nir
def miri_audit():
    rng=np.random.default_rng(775321)
    inject=[];pieces=[];solutions=[];images={}
    for i in range(3):
        ss=init(i);a,b=ss[:2];label=a['filter'];scale=a['sig'];guess=(-1020.,-890.)
        f=fit(ss,guess);res=a['z']-b['z']
        yy,xx=np.indices(a['z'].shape)
        for j in range(4):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                l=np.nanmedian(a['ints'][j::4],axis=0)-np.nanmedian(b['ints'][j::4],axis=0)
            r=fit(ss,guess,z=l)
            pieces.append(dict(channel=label,id=j,east=r['east'],north=r['north'],peak=r['peak'],rms=r['rms']))
        # Fixed-aperture paired roll tests elsewhere on the same annulus. These
        # positions overlap and probe local bias; they are not independent nights.
        for j,phi in enumerate(np.linspace(0,2*np.pi,44,endpoint=False)):
            u=1340.*np.array([np.cos(phi),np.sin(phi)])
            if np.linalg.norm(u-np.array(guess))<720.:continue
            v=xy(ss,u)
            # Restrict off-axis controls to quadrants clear of the 4QPM boundaries.
            if np.min(abs(v-np.array([a['x0'],a['y0']])))<3.2:continue
            amps=f['peak']*rng.uniform(.88,1.12,size=2)
            source=[amps[h]*shape(xx-p[0],yy-p[1],scale*(1.+rng.uniform(-.06,.06)),['moffat','airy','gauss'][j%3])
                    for h,p in enumerate(v)]
            z=res+source[0]-source[1]
            r=fit(ss,u+rng.normal(size=2)*20,z=z)
            inject.append(dict(channel=label,angle=phi,east=u[0],north=u[1],e_diff=r['east']-u[0],n_diff=r['north']-u[1],
                peak=r['peak'],sig=r['sigma_pix'],ok=r['ok']))
        v=xy(ss,[f['east'],f['north']])
        vec=[f['peak']*shape(xx-p[0],yy-p[1],f['sigma_pix'],'gauss') for p in v]
        sy,sx=int(np.round(a['y0'])),int(np.round(a['x0']))
        cut=(slice(sy-22,sy+23),slice(sx-22,sx+23))
        pred=vec[0]-vec[1]
        images[label+'_roll']=res[cut];images[label+'_model']=pred[cut]
        images[label+'_centers']=v-[sx-22,sy-22];images[label+'_star']=[a['x0']-(sx-22),a['y0']-(sy-22)]
        beta=[v for v in inject if v['channel']==label]
        err=np.array([[v[t] for t in ('e_diff','n_diff')] for v in beta])
        spread=np.std([[v['east'],v['north']] for v in pieces if v['channel']==label],axis=0)
        # Preserve uncertainties from correlated data as diagnostics only.
        record=dict(channel=label,mjd=(a['time']+b['time'])/2,n_control=len(err),**f,split_sd_e=spread[0],split_sd_n=spread[1],
              control_med_e=np.median(err[:,0]),control_med_n=np.median(err[:,1]),control_rms_e=np.mean(err[:,0]**2)**.5,
              control_rms_n=np.mean(err[:,1]**2)**.5,control_r68=np.percentile(np.linalg.norm(err,axis=1),68))
        print(label,np.round([f['east'],f['north'],*spread,record['control_r68']],2),flush=True)
        solutions.append(record)
    save('miri_control',inject);save('miri_split',pieces);save('miri_solution',solutions)
    np.savez_compressed(HERE/'miri_cutouts.npz',**images)
    return solutions
def cross_map(data,center=(27.5,28.7),parity=0):
    r,s,e,flux,X,Y,use=data
    d=np.hypot(X-center[0],Y-center[1])
    group=((X+Y)%2) if parity==0 else (X%2 if parity==1 else Y%2)
    out=np.zeros_like(s);scores=[]
    for test in (0,1):
        # Estimate the empirical spectral shape from complementary spaxels.
        # The source position comes from spatial amplitudes on the held-out set.
        train=(d<4.)&use&(group!=test)
        F=r[:,train]/np.maximum(s[train],1.e-6)
        vals,v=np.linalg.eigh(F.T@F)
        T=F@v[:,-1];T/=np.linalg.norm(T)
        q=r.reshape(len(r),-1).T@T
        q=q.reshape(s.shape)
        q*=np.sign(np.mean(q[train&(d<1.9)]))
        out[group==test]=q[group==test]
        scores.append(np.mean(q[train&(d<1.9)]))
    return out
def gaussfit(X,Y,A,guess=(27.7,28.7),radius=3.7,order=1,elliptic=True):
    r=np.hypot(X-guess[0],Y-guess[1]);ok=r<radius
    y=Y[ok]-guess[1];x=X[ok]-guess[0];s=A[ok]
    scale=np.percentile(s,97.);s=s/scale
    def loss(p):
        x0,y0,sw,sv,k,peak,a,b,c=p
        y1=(y-y0-k*(x-x0))/sv
        return peak*np.exp(-.5*((x-x0)**2/sw**2+y1*y1))+a+b*x+c*y-s
    v=1.e-6 if not order else .3;w=.45 if elliptic else .00001
    start=[0.,0.,.8,.8,0.,1.,0.,0.,0.]
    lo=[-1.5,-1.5,.42,.42,-w,.1,-.5,-v,-v];hi=[1.5,1.5,1.6,1.6,w,3.,.5,v,v]
    f=least_squares(loss,start,bounds=(lo,hi),loss='soft_l1',f_scale=.04)
    u=f.x
    return dict(x=u[0]+guess[0],y=u[1]+guess[1],sx=u[2],sy=u[3],shear=u[4],peak=u[5]*scale,rms=np.std(f.fun)*scale)
def nirspec():
    w,z,e=nir.read()
    rows=[];stars=[];maps={}
    for j,(lo,hi) in enumerate([(3.7,3.96),(4.14,4.42),(4.42,4.68),(4.68,4.96),(4.96,5.23),(4.14,5.23)]):
        idx=(w>=lo)&(w<hi)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            im=np.nanmedian(z[idx],axis=0)
        centers=[]
        for r,R in [(3.,9.),(4.,10.),(5.,12.),(4.5,9.5)]:
            for met in ['log','sqrt']:
                c,loss=nir.centers(im,rmin=r,rmax=R,metric=met)
                stars.append(dict(lo=lo,hi=hi,r=r,R=R,metric=met,x=c[0],y=c[1],loss=loss));centers.append(c)
        primary=np.median(centers,axis=0)
        vals=[]
        for hp in (7.,14.):
            data=nir.clean(w,z,e,lo,hi,sigma=hp)
            X,Y=data[4:6]
            for parity in range(3):
                S=cross_map(data,parity=parity)
                if parity==0 and hp==7.:
                    maps[f'S{j}']=S;maps[f'A{j}']=im
                for rad in (3.,3.7,4.6):
                    for order,ellip in ((0,True),(1,False),(1,True)):
                        r=gaussfit(X,Y,S,radius=rad,order=order,elliptic=ellip)
                        sky=(np.array([r['x'],r['y']])-primary)*[-100.,100.]
                        rows.append(dict(band=j,low=lo,high=hi,smooth=hp,split=parity,radius=rad,order=order,ellip=ellip,
                                **r,xa=primary[0],ya=primary[1],east=sky[0],north=sky[1]))
                        vals.append(sky)
        print(lo,hi,'A',primary.round(3),'sky',np.round(np.median(vals,axis=0),2),'scatter',np.round(np.std(vals,axis=0),2),flush=True)
    save('nir_bands',rows);save('nir_primary',stars)
    np.savez_compressed(HERE/'nir_cutouts.npz',**maps)
if __name__=='__main__':miri_audit();nirspec()

