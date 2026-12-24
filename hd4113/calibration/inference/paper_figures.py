"""Science figures from saved observations and posterior samples. No simulated measurements."""
import argparse
from pathlib import Path
from scipy.ndimage import gaussian_filter
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from illustrate import *
from setup_fit import XY,DATES,fitted
from predictions import stats

def subsample(d,n,seed=1037):
    return take(d,np.random.default_rng(seed).choice(len(d['star']),n,replace=False))
def timeyr(jd):return 2000.+(jd-2451545.)/365.25
def makejd(year):return 2451545.+365.25*(year-2000.)
def cap(ax,title):
    frame(ax);ax.set_title(title,loc='left',color=NAVY,fontweight='semibold',fontsize=8.6,pad=6)
def velocity(base):
    d=read(base)
    mod=fitted(base)
    r=mod.rows[mod.rows[:,1]==0]; t=r[:,0]; k=r[:,4].astype(int)
    sm=subsample(d,780)
    v=np.zeros((len(sm['star']),len(k)));err=np.zeros(len(k))
    fig=plt.figure(figsize=(7.02,4.45))
    g=fig.add_gridspec(3,2,width_ratios=[1.42,1],height_ratios=[1,1,.70],hspace=.28,wspace=.35)
    outer=fig.add_subplot(g[:2,0]);inner=fig.add_subplot(g[:2,1]);res=fig.add_subplot(g[2,:])
    keys=mod.meta.get('rv_keys',['C98','C07','MIKE','Keck1','Keck2','PFS1','PFS2'])
    for j,(group,name) in enumerate(zip(mod.meta['n_rv'],keys)):
        v[:,k==j]=r[k==j,2]-sm['offset_'+group][:,None]
        err[k==j]=np.hypot(r[k==j,3],np.median(d['J_'+name]))
    b=orbit(sm,'b',t)[1];c=orbit(sm,'C',t)[1]
    med=lambda x:np.median(x,axis=0)
    near=(t-np.median(d['Tp_b']))/np.median(d['P_b'])
    dx=(near-np.rint(near))*np.median(d['P_b'])
    u=np.linspace(1998.7,2027.3,174)
    band(outer,u,orbit(sm,'C',makejd(u))[1],NAVY)
    day=np.linspace(-58,79,345)
    phase_date=sm['Tp_b'][:,None]+day
    band(inner,day,orbit(sm,'b',phase_date)[1],NAVY)
    def members(prefix):return np.array([keys[j].startswith(prefix) for j in k])
    for mask,label,marker,color in [(members('C'),'CORALIE','o',BLUE),(members('MIKE'),'MIKE','s',GOLD),(members('Keck'),'HIRES','^',COPPER),(members('PFS'),'PFS','D',TEAL)]:
        if not mask.any():continue
        def points(ax,x,y):
            ax.errorbar(x[mask],y[mask],err[mask],marker=marker,ls='none',color=color,ms=3.2,label=label,
                       alpha=.85,elinewidth=.56,mfc=color,mec='white',mew=.3,zorder=4)
        points(outer,timeyr(t),med(v-b))
        points(inner,dx,med(v-c))
        points(res,timeyr(t),med(v-c-b))
    outer.set(xlim=(1998.5,2027.5),ylabel=r'RV of A from C (m s$^{-1}$)',xlabel='Year')
    inner.set(xlim=(day.min(),day.max()),ylabel=r'RV of A from b (m s$^{-1}$)',xlabel='Days from periastron')
    res.axhline(0,color=NAVY,lw=.8)
    res.set(xlim=(1998.5,2027.5),ylabel=r'Residual (m s$^{-1}$)',xlabel='Year')
    for a in [outer,res]:
        a.xaxis.set_major_locator(MultipleLocator(5));a.xaxis.set_minor_locator(MultipleLocator(1))
    inner.xaxis.set_major_locator(MultipleLocator(25));inner.xaxis.set_minor_locator(MultipleLocator(5))
    cap(outer,'a   Outer orbit');cap(inner,'b   Inner orbit near periastron')
    frame(res)
    outer.legend(loc='upper left',ncol=2,fontsize=7,columnspacing=.7,handletextpad=.25)
    # Give both upper panels room for the distinct abscissas.
    a=res.get_position()
    res.set_position([a.x0,a.y0-.105,a.width,a.height+.008])
    save(fig,'velocities')

def orbits(base):
    joint=base in ['joint','extended']
    prefix=base+'_' if joint else ''
    cases=[(base,TEAL,'Reference'),(prefix+'nosp' if joint else 'nosp2',BLUE,'Omit SPHERE'),(prefix+'old',COPPER,'Published SPHERE')]
    f=plt.figure(figsize=(7.02,4.95))
    gs=f.add_gridspec(2,2,width_ratios=[1.,1.45],height_ratios=[1,1.12],wspace=.36,hspace=.27)
    plane=f.add_subplot(gs[:,0]);sep=f.add_subplot(gs[0,1]);ang=f.add_subplot(gs[1,1])
    year=np.linspace(2014.5,2028.7,192);t=makejd(year)
    for k,(name,col,desc) in enumerate(cases):
        d=subsample(read(name),680)
        z=en(d,t)
        if k==0:
            band(sep,year,rho(z),TEAL,'Reference')
            ii=np.arange(0,120)
            a=take(d,ii)
            dates=a['Tp_C'][:,None]+365.25*a['P_C'][:,None]*np.linspace(-.5,.5,240)[None,:]
            # Jacobi ellipse, used only for the orbit overview.
            track=orbit(a,'C',dates)[0]*a['parallax'][:,None]*.001
            plane.plot(track.imag.T,track.real.T,color=TEAL,alpha=.075,lw=.52,rasterized=True)
        else:
            sep.plot(year,np.median(rho(z),axis=0),color=col,ls=['-','--',':'][k],lw=1.1)
        a=np.quantile(pa(z),[.16,.5,.84],axis=0)
        ang.fill_between(year,a[0],a[2],color=col,alpha=.14,lw=0)
        ang.plot(year,a[1],label=desc,color=col,lw=1.3,ls=['-','--',':'][k])
    def show(x,r,dr,p,dp,col,marker,label):
        for ax,y,dy in [(sep,r,dr),(ang,p,dp)]:
            ax.errorbar(x,y,yerr=dy,ls='none',marker=marker,color=col,ms=4.,mfc=('white' if marker in ('D','s') else col),mew=.8,
                    elinewidth=.82,capsize=1.8,label=label,zorder=6)
    new=list(csv.DictReader((PAPER/'sphere_astrometry.csv').open()))
    for role,lab,c,m in [('orbit','H2',TEAL,'o'),('validation','K1, J3',PURPLE,'D')]:
        u=[r for r in new if r['use']==role]
        x,r,dr,p,dp=np.array([[float(q[k]) for q in u] for k in ['mjd_utc','rho_mas','e_rho_mas','pa_deg','e_pa_deg']])
        show(timeyr(x+2400000.5),r,dr,p,dp,c,m,lab)
    show(timeyr(IMAGE_JD),RHO,SIG_R,np.rad2deg(PA),np.rad2deg(SIG_T/RHO),COPPER,'s','Literature')
    show(timeyr(DATES),rho(XY),np.zeros(2),pa(XY),np.zeros(2),NAVY,'*','GRAVITY')
    _,tt,xy,cov=relative()
    plane.plot(.001*xy[:4,0],.001*xy[:4,1],'o',ms=3.8,mfc='white',mec=TEAL,mew=.8,zorder=8)
    plane.plot(.001*xy[4:,0],.001*xy[4:,1],'*',ms=6,mfc=NAVY,mec=NAVY,mew=.6,zorder=8)
    plane.plot(0,0,'*',ms=9,color=GOLD,mec='#AC671F',mew=.5,zorder=9)
    plane.set_aspect('equal',adjustable='box')
    # Set the frame from all plotted paths. The apparent apastron can fall
    # on either side of the star when the position angles are changed.
    edges=lambda a:(a.min()-.072,a.max()+.072)
    plane.set(xlim=edges(track.imag)[::-1],ylim=edges(track.real),xlabel='East (arcsec)',ylabel='North (arcsec)')
    for ax in [sep,ang]:
        ax.set_xlim(year[0],year[-1]);ax.xaxis.set_major_locator(MultipleLocator(3));ax.xaxis.set_minor_locator(MultipleLocator(1))
    sep.set(ylabel='Separation (mas)',ylim=(475,898));sep.tick_params(labelbottom=False)
    ang.set(xlabel='Year',ylabel='Position angle (deg)',ylim=(35.55,42.75))
    plane.xaxis.set_major_locator(MultipleLocator(.5))
    plane.yaxis.set_major_locator(MultipleLocator(.5))
    handles,labels=ang.get_legend_handles_labels()
    sep.legend(handles[3:],labels[3:],loc='upper left',ncol=2,columnspacing=.55,handletextpad=.18,fontsize=6.8,borderpad=.32)
    ang.legend(handles[:3],labels[:3],loc='lower center',bbox_to_anchor=(.4,-.39),ncol=3,fontsize=6.8,handletextpad=.38,columnspacing=.8)
    cap(plane,'a   Apparent orbits of C');cap(sep,'b   Projected separation');cap(ang,'c   Orientation of the measured arc')
    save(f,'outer_orbits')

def density(base):
    d=read(base)
    alt=base+'_gate4' if base in ['joint','extended'] else 'thin'
    fig=plt.figure(figsize=(7.05,4.40))
    gs=fig.add_gridspec(2,2,hspace=.50,wspace=.32)
    x=fig.add_subplot(gs[0,0]);y=fig.add_subplot(gs[0,1]);p=fig.add_subplot(gs[1,0]);i=fig.add_subplot(gs[1,1])
    def jointplot(ax,a,b,xlim,ylim):
        H,X,Y=np.histogram2d(a,b,bins=(112,105),range=(xlim,ylim))
        Z=gaussian_filter(H.T,1.55)
        v=np.sort(Z.ravel())[::-1]
        levels=np.interp([.95,.68],np.cumsum(v)/v.sum(),v)
        xa=(X[1:]+X[:-1])/2;ya=(Y[1:]+Y[:-1])/2
        ax.contourf(xa,ya,Z,levels=[*levels,Z.max()+.05],colors=['#C7E5E1','#78C2BB'])
        ax.contour(xa,ya,Z,levels=levels,colors=[TEAL,NAVY],linewidths=[.65,.82])
        ax.set(xlim=xlim,ylim=ylim)
    jointplot(x,d['i_b'],d['node_b'],(10,155),(-110,80))
    x.set(xlabel=r'$i_{\rm b}$ (deg)',ylabel=r'$\Omega_{\rm b}$ (deg)')
    jointplot(y,d['P_C'],d['m_C'],(131,271),(53,62))
    y.set(xlabel=r'$P_{\rm C}$ (yr)',ylabel=r'$m_{\rm C}$ ($M_{\rm Jup}$)')
    cap(x,'a   Inner orbital pole');cap(y,'b   Mass and period of C')
    series=[(d,TEAL,'Reference','-'),(read(alt),BLUE,'Gate 4 only' if base in ['joint','extended'] else '552 CCDs','--')]
    if base=='extended':
        w=None
        series.append((read('public'),COPPER,'Public RVs',':'))
    else:
        with np.load(OUTPUT/'student6.npz') as f:
            w=np.exp(f['logw']-np.max(f['logw']))
        sd=take(read('main'),slice(None,None,2))
        series.append((sd,COPPER,r'Student $t_6$',':'))
    for ax,key,xx,caption,xlab in [(p,'m_b',np.linspace(1.,4.3,191),'c   Mass of b',r'$m_{\rm b}$ ($M_{\rm Jup}$)'),
                                    (i,'mutual',np.linspace(0,180,181),'d   Mutual inclination',r'$I_{\rm bC}$ (deg)')]:
        for a,col,label,lin in series:
            weight=w if col==COPPER else None
            hist,_=np.histogram(a[key],bins=xx,weights=weight)
            pdf=gaussian_filter(hist.astype(float),1.75)/(np.diff(xx)*np.sum(hist))
            ax.plot((xx[1:]+xx[:-1])/2,pdf,color=col,lw=1.44,label=label,ls=lin)
            if col==TEAL:ax.fill_between((xx[1:]+xx[:-1])/2,0,pdf,color=col,alpha=.095)
        ax.set(xlabel=xlab,ylabel='Density',xlim=(xx.min(),xx.max()),ylim=(0,None))
        cap(ax,caption)
        ax.tick_params(axis='y',labelsize=7)
    i.axvline(90,color=GREY,ls=(0,(4,3)),lw=.8,zorder=0)
    i.set_xticks([0,30,60,90,120,150,180])
    i.legend(loc='upper left',borderpad=.25,fontsize=7)
    save(fig,'posterior')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--base',default='joint')
    p.add_argument('plots',nargs='*')
    a=p.parse_args()
    for name in a.plots or ['velocity','orbits','density']:
        globals()[name](a.base)
        print('figure ready',name,flush=True)
