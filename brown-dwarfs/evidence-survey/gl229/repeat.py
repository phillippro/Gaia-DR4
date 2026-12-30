"""Compare nearly repeated orbital phases directly, without a learned BD line pattern.
Use only observations with predicted velocity separations differing by under
1.5 km/s, less than half the resolution element. Both nods and nearby days
share systematics: do not count all cross-pairs as independent data.
"""
from prepare import *
from template import components
def cross(first,second,v0=0.,remove_A=True):
    x,y,w,s=first
    z,b,u,q=second
    if remove_A:
        y,_=project(y,w,s)
        b,_=project(b,u,q)
    ok=(w>0);good=(u>0)
    # Keep a fixed pixel set over a +/- 2.2 km/s shift. Exclude edges of
    # gaps and masked wavelengths before computing the relative shift.
    for j in range(-3,4):
        good&=np.interp(z+j,x,ok.astype(float),left=0.,right=0.)>.5
    if good.sum()<90:return None
    variance=1./u[good]+1./np.maximum(.01,np.interp(z[good],x,w))
    weight=1./variance
    # Cubic interpolation of unsmoothed noisy pixels induces a 1-pixel
    # optimization alias at the fractional-pixel location of minimum variance.
    # Apply a fixed low pass to both spectra and search the full interval.
    def filtered(v,mask):
        return smooth(v*mask,1.15)/np.maximum(.1,smooth(mask.astype(float),1.15))
    spline=CubicSpline(x[ok],filtered(y,ok)[ok])
    b=filtered(b,u>0)
    pix=z[good];cent=pix-pix.mean()
    def loss(v,ret=False):
        # Positive v means that the later spectrum is shifted to the red.
        template=spline(pix+v0-v)
        residual,beta=project(b[good],weight,template)
        cost=.5*good.sum()*np.log(weight@(residual**2)/good.sum())
        return (cost,beta) if ret else cost
    abscissa=np.arange(-2.4,2.401,.12)
    center=abscissa[np.argmin([loss(d) for d in abscissa])]
    fit=minimize_scalar(loss,bounds=(center-.13,center+.13),method='bounded')
    v=fit.x;res,scale=loss(v,True)
    step=.03
    j=(loss(v+step)+loss(v-step)-2*res)/step**2
    return dict(velocity=v,err=np.sqrt(1./max(.001,j)),scale=scale[-1],n=good.sum(),cost=res,zero=loss(0.))
def task(i):
    var,tag=divmod(i,2)
    mode=['mixed','common','standard','local','mixed','mixed','mixed','mixed'][var]
    inject=0. if var<6 else (.4 if var==6 else -.4)
    d=processed(tag,mode,.92 if var==4 else .78)
    rows=[]
    for k,q in enumerate(d):
        spectra={i:components(q,i) for i in np.flatnonzero(ROLE=='B')}
        for a in spectra:
            for b in spectra:
                if E[b]<=E[a] or abs(REL[b]-REL[a])>1.5 or max(E[a],E[b])>=7:continue
                z=cross(spectra[a],spectra[b],inject,remove_A=var!=5)
                if z:
                    delta=REL[b]-REL[a]
                    coef=.65/1.65-.473
                    rows.append(dict(task=i,calibration=mode,band=tag,segment=k+3+tag*6,
                          first=a,last=b,e1=E[a],e2=E[b],days=T[b]-T[a],delta=delta,inject=inject,
                          approx=z['velocity']-coef*delta,**z))
    write('repeat_%02d'%i,rows)
    print(i,len(rows))
if __name__=='__main__':task(int(sys.argv[1]))

