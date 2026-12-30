"""Fit the third resolved light source in USco 1610-1913.

An isolated B would share a point spread function with Aa. Use A as
the high-S/N template, including any Ab light at an initially unknown
vector d. If A=(1+f T_d)PSF, B=b T_w (1+f T_d)^-1 A. Fit in the
native B pixels, giving the noisy star its measured errors. Here w is
the difference of the centring residuals between the two cutouts.
Find a common position on the sky from held-out exposures per night.
Do not use the 2007 mask position or the prior orbital trajectory.
"""
from ao_centres import *
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_laplace
from scipy.interpolate import RectBivariateSpline

M=('native','wings','curve','nosky','echo1','positive','inner','gradient')
def matrix(h):
    t=np.radians(float(h['pa']))
    c,s=np.cos(t),np.sin(t)
    return float(h['px'])*np.array([[-c,s],[s,c]])
def init_data(h,source,z,model):
    X,Y=coord(len(z[0]));tx,ty=map(float,[source['xa'],source['ya']])
    ax,ay=np.rint([tx,ty]).astype(int)
    dx,dy=np.rint([float(source['xb']),float(source['yb'])]).astype(int)
    p,q=prep(cutout(z[0],ax,ay)),prep(cutout(z[1],dx,dy))
    a=spline_filter(p[2])
    L=23 if model=='inner'else 31
    w=(X*X+Y*Y<L*L)&~q[3]
    if model=='wings':w&=(X*X+Y*Y>4)
    u=X[w];v=Y[w];b=q[2][w];er=max(.003,q[-1])
    # Down-weight the core for small optical differences between the
    # fields. The template is far brighter than the noisier wide object.
    sd=np.sqrt(er**2+(.03*b)**2+.003**2*abs(b))
    sv=[np.ones_like(u),u/25.,v/25.]
    if model=='curve':sv+=[u*u/600.,v*v/600.,u*v/600.]
    if model=='gradient':
        sv+=[gaussian_laplace(p[2],1.1)[w],gaussian_filter(p[2],3.)[w]-gaussian_filter(p[2],10.)[w]]
    base=np.array(sv).T
    k=np.array([dx-ax,dy-ay]);W=np.array([float(source['xb'])-tx,float(source['yb'])-ty])-k
    def res(t,y=None):
        x1,y1,scale=t[:3]
        x=u-x1;y0=v-y1
        obj=evaluate(a,x,y0)
        if len(t)>3+len(sv):
            mx,my,f=t[-3:]
            obj+=f*evaluate(a,x-mx,y0-my)
            if model not in ('echo1','positive'):
                obj+=f*f*evaluate(a,x-2*mx,y0-2*my)
        return (obj*scale+base@t[3:3+len(sv)]-b)/sd
    init=np.r_[W,1.,np.zeros(len(sv))]
    lo=np.r_[W-2.5,.2,np.full(len(sv),-.35)];hi=np.r_[W+2.5,3.,np.full(len(sv),.35)]
    def solve1(x,l,h):
        return least_squares(res,x,bounds=(l,h),loss='soft_l1',f_scale=2.,x_scale='jac',max_nfev=60,ftol=2.e-8)
    fit0=solve1(init,lo,hi)
    delta=np.zeros_like(X)
    delta[w]=np.clip(res(fit0.x),-5.,5.)
    # Match the primary core to the signed residual. A companion to
    # A gives a positive peak in the A-predicts-B residual.
    core=np.exp(-.5*((X+ax-tx)**2+(Y+ay-ty)**2)/1.65**2)
    peak=fftconvolve(delta,core[::-1,::-1],mode='same')/np.sqrt(np.sum(core**2))
    m=matrix(h)
    en=np.linspace(-260.,260.,53)
    E,N=np.meshgrid(en,en)
    ab=np.linalg.solve(m,np.stack([E.ravel(),N.ravel()]))
    x,y=ab.reshape(2,*E.shape)+fit0.x[:2,None,None]
    grid=evaluate(spline_filter(peak),x,y)
    if model=='positive':grid*=-1.
    def fn(g):
        band=(E**2+N**2>=75.**2)&(E**2+N**2<=215.**2)
        j=np.unravel_index(np.argmax(np.where(band,g,-np.inf)),g.shape)
        pos=np.array([E[j],N[j]])
        control=(np.hypot(E-pos[0],N-pos[1])>45.)&band
        return pos,g[j],g[j]/max(.01,mad(g[control]))
    def finish(training,tags,diag):
        start,mx,score=fn(training)
        sample,_,_=fn(grid)
        pp=np.unravel_index(np.argmin((E-start[0])**2+(N-start[1])**2),E.shape)
        test=grid[pp]
        pos=np.linalg.solve(m,start)
        sign=1. if model=='positive'else -1.
        f2=solve1(np.r_[fit0.x,pos,sign*.06],np.r_[lo,pos-3.9,min(sign*.32,sign*.0001)],
                  np.r_[hi,pos+3.9,max(sign*.32,sign*.0001)])
        dx2,dy2=f2.x[:2]+k;ox,oy=f2.x[-3:-1]
        peakE,peakN=m@np.array([ox,oy])
        return dict(i=h['i'],date=h['date'],band=h['filter'],model=model,train=tags,n=len(b),
            xa=tx,ya=ty,xb=tx+dx2,yb=ty+dy2,ux=ox,uy=oy,E=peakE,N=peakN,dflux=abs(f2.x[-1]),
            dm=-2.5*np.log10(abs(f2.x[-1])),bflux=f2.x[2]*q[-2]/p[-2],
            E0=start[0],N0=start[1],scan=mx,snr=score,held=test,dev=np.linalg.norm(sample-start),fitdev=np.linalg.norm(pos-f2.x[-3:-1]),
            ok=int(fit0.success and f2.success),cost0=fit0.cost,cost=f2.cost,gain=fit0.cost-f2.cost,
            scatter=mad(res(f2.x)),noise=er,**diag)
    return grid,fn,finish

def main(model):
    hdr=rd(S0/'w34_AB.csv')
    source={r['i']:r for r in rd(Q/'precise_w34.csv')if r['model']=='peak5'}
    with np.load(S0/'w34_AB.npz')as a:
        raw=a['data'].astype(float)
        if model!='nosky':raw-=a['reference']
    # In 2007 March the PSF is too broad and in L' the wide object's
    # signal is too weak to deblend via a noisy cross-field template.
    idx=[i for i,r in enumerate(hdr) if r['date']>='2011'and r['filter']!='Lp']
    pre={i:init_data(hdr[i],source[hdr[i]['i']],raw[i],model)for i in idx}
    rows=[]
    for d in sorted(set(hdr[i]['date']for i in idx)):
        subset=[i for i in idx if hdr[i]['date']==d]
        mm=lambda a:np.median([pre[i][0]for i in a],axis=0)
        f=pre[subset[0]][1];p,g,s=f(mm(subset))
        print(d,model,len(subset),p,g,s,flush=True)
        for i in subset:
            h=hdr[i]
            def sep(j):
                return np.linalg.norm([int(h[k])-int(hdr[j][k])for k in ['ax','ay']])
            hold=[j for j in subset if sep(j)>25.]
            if len(hold)<2:hold=[j for j in subset if j!=i]
            rows.append(pre[i][2](mm(hold),len(hold),dict(allE=p[0],allN=p[1],allS=s)))
    save(Q/f'field_w34_{model}.csv',rows)
if __name__=='__main__':main(M[int(os.getenv('SLURM_ARRAY_TASK_ID',0))])
