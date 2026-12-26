"""Generate vector figures directly from the released numerical tables."""
from study import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter,FuncFormatter,FixedLocator,NullFormatter
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory

F=ROOT/'figures'
F.mkdir(exist_ok=True)
N='#163750'; T='#006F67'; C='#B24B28'; B='#345CA3'; G='#536E81'
L='#D6E1E6'; M='#91A7B4'; PALE='#EAF3F2'; ROSE='#F9EEE8'; DARK='#162D38'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.6,'axes.labelsize':8.8,
    'axes.edgecolor':'#8197A5','axes.labelcolor':N,'axes.linewidth':.65,'axes.titlepad':8,
    'axes.titlesize':9.4,'axes.titleweight':'bold','text.color':N,
    'xtick.color':N,'ytick.color':N,'xtick.labelsize':8.0,'ytick.labelsize':8.,
    'legend.fontsize':7.7,'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,
    'grid.color':L,'grid.linewidth':.5,'lines.linewidth':1.45,'xtick.major.size':3,'ytick.major.size':3,
    'axes.axisbelow':True,'mathtext.fontset':'dejavusans','axes.spines.top':False,
    'axes.spines.right':False,'legend.handletextpad':.45,'legend.borderaxespad':.25})
def save(fig,name):
    fig.savefig(F/(name+'.pdf'),bbox_inches='tight',pad_inches=.045,
        metadata={'Title':name.replace('_',' ').title(),'Creator':'Matplotlib','CreationDate':None})
    plt.close(fig)
def line(c,label,lw=1.7,ls='-'):
    return Line2D([],[],color=c,lw=lw,ls=ls,label=label)
def dot(c,label,mark='o'):
    return Line2D([],[],ms=5.3,marker=mark,linestyle='none',color=c,label=label)
def tag(a,title,axis='y'):
    a.set_title(title,loc='left',color=N)
    a.grid(axis=axis)
def annual_axis(a):
    a.axvspan(335.25,395.25,color='#EFE5D5',alpha=.75,lw=0,zorder=-2)
    a.axvline(365.25,color=G,ls=':',lw=1.)
    a.set_xlim(100,1000)
    a.set_xscale('log')
    a.xaxis.set_major_locator(FixedLocator([100,160,250,385.2,642,1000]))
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,_: '%g'%x))
    a.xaxis.set_minor_formatter(NullFormatter())
    a.tick_params(which='minor',bottom=False)
    a.set_xlabel('Trial period (days)')

def lead():
    a=table('new_cohort_summary',OBS)
    a=a[(a.method=='median')&(a.model=='G_only')].set_index('sample')
    b=table('transfer')
    b=b[(b.method=='median')&(b.reference=='old')&(b.model=='visits')].set_index('sample')
    fig,axes=plt.subplots(1,2,figsize=(6.58,1.84),gridspec_kw={'wspace':.20})
    for i,(d,xlim,title,xlab) in enumerate([(a,(-12,205),'A   Near-annual suppression','Paired contrast (μas)'),
            (b,(-18,55),'B   Forecast accuracy','Paired improvement (μas)')]):
        ax=axes[i];tag(ax,title,'x')
        ax.axvline(0,c=G,lw=.9,ls='--')
        ax.axhspan(1.57,2.43,color=PALE,zorder=-5)
        for j,(side,col) in enumerate([('all',T),('blue',B),('red',C)]):
            r=d.loc[side]
            y=2-j
            lo,hi=(r.lower,r.upper) if i==0 else (r.lo,r.hi)
            ax.plot([lo,hi],[y,y],lw=2.45,color=col,solid_capstyle='round')
            ax.plot(r['median'],y,'o',color=col,mec='white',mew=.8,ms=7)
            ax.text(r['median'],y+.19,f"{r['median']:.1f}",va='bottom',ha='center',fontsize=8.2,color=col,fontweight='bold')
        ax.set(xlim=xlim,ylim=(-.41,2.66),xlabel=xlab)
        ax.set_yticks(range(3),['Red   20','Blue   13','All   33'] if not i else ['','',''])
        ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
        ax.set_xticks([0,50,100,150,200] if i==0 else [-10,0,10,20,30,40,50])
    save(fig,'lead')
def annual():
    f=table('adjacent_spectra')
    t=table('new_cohort_stars',OBS).query("model=='G_only' and method=='median'")
    fig,(a,b)=plt.subplots(1,2,figsize=(6.65,2.38),gridspec_kw={'width_ratios':[1.11,1.],'wspace':.34})
    tag(a,'A   Fitted orbital power')
    for k,c,label in [('raw',G,'No correction'),('G_only',B,'G only'),('visits',T,'Visit model')]:
        d=f[f.model==k].sort_values('days')
        a.plot(d.days.values,d['median'].values,c=c,label=label,lw=1.28)
    annual_axis(a)
    a.set_ylabel('Median fraction of variance fitted')
    a.set_ylim(0.,a.get_ylim()[1]*1.27)
    a.legend(loc='upper right',handlelength=1.35,fontsize=7)
    tag(b,'B   Contrast for each star','x')
    t=t.sort_values('contrast')
    x=t.contrast.to_numpy()
    y=np.arange(len(x))
    colors=t.side.map({'blue':B,'red':C}).values
    b.axvline(0,c=G,ls=':',lw=1.)
    b.hlines(y,0,x,color=colors,lw=1.25,alpha=.62)
    b.scatter(x,y,c=colors,s=11,linewidths=0)
    b.set_xlabel('385.2 d minus reference mean (μas)')
    b.set_yticks([0,15,32],[1,16,33])
    b.set_ylabel('Rank among 33 stars')
    b.set_ylim(-1.5,34.)
    b.legend(handles=[dot(B,'Blue'),dot(C,'Red')],loc='upper left',ncol=1,handlelength=.8)
    save(fig,'annual')

def fov():
    t=table('diagnostics')
    d=t[(t.method=='median')&(t.training=='all')]
    fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.60),gridspec_kw={'wspace':.41})
    for ax,k,title,yl in [(a,'gain','A   Prediction gain','Old minus visit RMS (μas)'),
                          (b,'fov_fit','B   Fitted field coefficient','Half the field difference (μas)')]:
        tag(ax,title)
        ax.axvspan(.545,1.545,color=PALE,lw=0,zorder=-1)
        ax.axhline(0 if ax==a else d.fov_frozen.iloc[0],c=G,ls='--',lw=.95)
        for tier,mk in [('screened','o'),('caution','^'),('orbit','s')]:
            x=d[d.tier==tier]
            ax.scatter(x.color.values,x[k].values,marker=mk,c=x.side.map({'red':C,'blue':B}).values,s=26,
                       edgecolors='white',linewidths=.5,zorder=3,alpha=.93)
        ax.set_xlim(.17,1.93);ax.set_xlabel('Gaia BP − RP (mag)')
        ax.set_xticks([.3,.6,.9,1.2,1.5,1.8])
        ax.set_ylabel(yl)
        if ax==b:
            ax.text(1.04, d.fov_frozen.iloc[0]+10.,'Frozen 91.2',ha='center',fontsize=7.5,color=G)
        ax.text(.5,.96,'Training interval',transform=ax.transAxes,ha='center',va='top',color=T,fontsize=7.5)
    fig.legend(handles=[dot(G,k,m) for k,m in [('Screened','o'),('Caution','^'),('Orbit listed','s')]]+
               [dot(B,'Blue'),dot(C,'Red')],loc='upper center',bbox_to_anchor=(.51,-.075),ncol=5,columnspacing=1.0)
    save(fig,'field')
def recovery():
    u=table('recovery')
    u=u[(u.method=='median')&(u['sample']=='all')]
    fig,(a,b)=plt.subplots(1,2,figsize=(6.56,2.55),gridspec_kw={'width_ratios':[1.20,1.],'wspace':.23})
    tag(a,'A   Successful searches','x')
    tag(b,'B   Gain over the old model','x')
    labels=[]
    b.axvline(0,c=G,ls='--',lw=.9)
    for j,(p,r) in enumerate([(p,r) for p in P for r in [300,600]]):
        y=5-j
        labels.append(f'{p:g} d   /   {r}')
        d=u[(u.days==p)&(u.radius==r)].set_index('model')
        if p==385.2:
            for ax in (a,b):ax.axhspan(y-.5,y+.5,color=PALE,zorder=-1)
        for k,c,mk,v in [('raw',M,'s',-.20),('old',C,'^',0),('visits',T,'o',.20)]:
            x=d.at[k,'fraction']*100
            a.plot([0,x],[y+v,y+v],lw=1.,c=c,alpha=.68)
            a.plot(x,y+v,marker=mk,ms=4.3,lw=0,color=c)
        v=d.loc['visits']
        b.plot([100*v.lo,100*v.hi],[y,y],lw=2.2,c=T,solid_capstyle='round')
        b.plot(100*v.delta_old,y,'o',c=T,ms=6.,mec='white',mew=.6)
    for ax in [a,b]:
        ax.set_yticks(np.arange(5,-1,-1),labels if ax==a else ['']*6)
        ax.set_ylim(-.54,5.55);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
    a.set_xticks(np.arange(0,101,20));a.set_xlim(-1,101)
    a.set_xlabel('Fraction within 2% of injected period (%)')
    b.set_xlabel('Change (percentage points)')
    fig.legend(handles=[dot(M,'No correction','s'),dot(C,'Old model','^'),dot(T,'Visit model')],
               loc='upper center',bbox_to_anchor=(.49,-.075),ncol=3)
    save(fig,'recovery')
if __name__=='__main__' and '--first' in sys.argv:
    lead();annual();fov();recovery()

def pic():
    v=table('pic_visits')
    q=table('pic_test').query("method=='median' and model=='visits'")
    fig,(a,b)=plt.subplots(1,2,figsize=(6.57,2.62),gridspec_kw={'width_ratios':[1.,1.07],'wspace':.60})
    tag(a,'A   β Pic c across 76 visits')
    x=v.median_visits_predicted_c.values/1.e3
    y=v.median_visits_no_c.values/1.e3
    alpha=q[q.outer=='predicted_b'].iloc[0]
    a.plot([-1.,1.],[-1.,1.],color=G,lw=1.2,ls='--',label='External orbit')
    a.plot([-1.,1.],np.array([-1.,1.])*alpha.alpha_fit/alpha.expected,color=C,lw=1.5,label='Fit to Gaia')
    a.scatter(x,y,c=T,s=13,edgecolors='white',linewidths=.35,zorder=3,alpha=.87)
    a.set(xlim=(-1.,1.),xlabel='Predicted displacement (mas)',ylabel='Observed AL residual (mas)')
    a.set_xticks([-1.,-.5,0,.5,1.])
    a.legend(loc='upper left',fontsize=7.2,handlelength=1.50)
    tag(b,'B   Effect of the outer orbit','x')
    b.axvline(alpha.expected/1.e3,color=G,lw=1.,ls='--')
    out=['predicted_b','free_b','curvature','no_b']
    for j,k in enumerate(out):
        r=q[q.outer==k].iloc[0];yy=3-j
        b.plot([r.lo/1000.,r.hi/1000.],[yy]*2,c=T,lw=2.1)
        b.plot(r.alpha_fit/1000.,yy,'o',c=T,mec='white',mew=.65,ms=6.5)
    b.set_yticks([0,1,2,3],['Omit b','Acceleration','Fit b scale','Predict b'])
    b.tick_params(axis='y',length=0)
    b.set_ylim(-.45,3.8)
    b.set_xlim(.42,.9)
    b.text(.64,3.45,'Expected 0.640',ha='center',color=G,fontsize=7.7)
    b.set_xlabel('Signed stellar semimajor axis (mas)')
    save(fig,'beta_pic')

def examples():
    t=table('orbit_examples')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.41),gridspec_kw={'wspace':.35})
    for ax,hip,lbl,var,col in [(a,86263,'A   ξ Ser · 2.2923 d','median_spectroscopic',T),
                              (b,51172,'B   HIP 51172 · 137.82 d','median_DR4_shape_free_orientation',B)]:
        tag(ax,lbl)
        u=t[t.hip_id==hip]
        x=u[var].values/1000.
        y=u.median_observed.values/1000.
        lim=1.05*np.max(np.abs(x))
        ax.plot([-lim,lim],[-lim,lim],ls='--',color=G,lw=1.)
        ax.scatter(x,y,color=col,s=15,linewidths=.4,edgecolors='white',alpha=.85)
        ax.set_xlim(-lim,lim)
        ax.set_xlabel('Fitted orbital contribution (mas)')
        ax.set_ylabel('Observed residual (mas)')
    save(fig,'other_orbits')

def target():
    d=table('tau_visits').query("method=='median' and fit=='base'")
    f=table('tau_curves')
    fig=plt.figure(figsize=(6.58,4.42))
    grid=fig.add_gridspec(2,2,hspace=.64,wspace=.40,height_ratios=[1.,1.07])
    a=fig.add_subplot(grid[0,:])
    tag(a,'A   τ Ceti after the external visit correction')
    y=d.residual_5.to_numpy()/1000.
    t=d.year.to_numpy()
    pred=d.predicted_590.to_numpy()/1000.
    a.axhline(0,color=M,lw=.8)
    a.vlines(t,y,pred,lw=.51,color=M,zorder=1)
    a.scatter(t,y,c=T,s=15,label='59 usable visits',edgecolors='white',linewidths=.3,zorder=3)
    a.scatter(t,pred,marker='x',linewidths=.85,s=16,c=C,label='Reported shape and size',zorder=2)
    a.set_ylabel('AL residual (mas)')
    a.set_xlabel('Barycentric Julian year')
    a.set_xlim(min(t)-.10,max(t)+.10)
    a.set_ylim(min(min(y),min(pred))-.09,max(max(y),max(pred))+.37)
    a.legend(loc='upper center',ncol=2,columnspacing=1.)
    b=fig.add_subplot(grid[1,0])
    tag(b,'B   Circular period search')
    for k,col,l in [('raw',M,'Raw'),('old',C,'Old'),('visits',T,'Visits')]:
        q=f[(f.fit=='base')&(f.model==k)].sort_values('days')
        b.plot(q.days.values,q.power.values,lw=1.15,c=col,label=l)
    annual_axis(b)
    b.set_ylabel('Fraction of variance fitted')
    b.set_ylim(0,b.get_ylim()[1]*1.28)
    b.legend(loc='upper center',ncol=3,fontsize=7,handlelength=1.1,columnspacing=.56)
    c=fig.add_subplot(grid[1,1])
    tag(c,'C   Can the orbit predict new visits?','x')
    w=table('tau_checks')
    w=w[(w.method=='median')&(w.fit=='base')].set_index('model')
    for j,(k,col) in enumerate(zip(['raw','old','visits'],[G,C,T])):
        r=w.loc[k]
        c.plot([r.lo,r.hi],[2-j]*2,lw=2.0,c=col)
        c.plot(r.gain,2-j,'o',c=col,ms=6.2,mec='white',mew=.75)
    c.axvline(0,c=M,ls='--',lw=1.)
    c.set_ylim(-.5,2.5)
    c.set_yticks([0,1,2],['Visits','Old','Raw'])
    c.set_xlabel('Gain from 385.2 d (μas)')
    save(fig,'tau_gaia')

def radial():
    v=table('rv_visits')
    q=meta('rv_check')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.57,2.55),gridspec_kw={'width_ratios':[1.18,1.],'wspace':.36})
    tag(a,'A   Lick radial velocities')
    p=np.linspace(0.,1.,501)
    a.scatter(v.phase.to_numpy(),v.resid.to_numpy(),s=5,c=G,alpha=.45,linewidths=0,zorder=1)
    v0=q['K_reference']*np.cos(2*np.pi*p+np.deg2rad(311.))
    a.plot(p,v0,c=C,lw=1.35,label='Published geometry')
    a.plot(p,-v0,c=C,lw=1.1,ls='--',label='Other node')
    a.plot(p,q['cos']*np.cos(2*np.pi*p)+q['sin']*np.sin(2*np.pi*p),c=T,lw=1.8,label='Circular RV fit')
    a.set_xlim(0.,1.)
    lim=max(52.,np.max(np.abs(v.resid))*1.05)
    a.set_ylim(-lim,lim)
    a.set_ylabel('RV residual (m/s)')
    a.set_xlabel('Phase at 385.2 d from J2017.5')
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.27),ncol=2,handlelength=1.55,columnspacing=.8,fontsize=7.2)
    tag(b,'B   Face-on orbit forecasts')
    c=table('face_fits').query("fit=='base' and method=='median' and model=='visits'")
    for fixed,col,marker,lab in [(True,C,'s','Fixed 590 μas'),(False,B,'o','Free radius')]:
        h=c[c.fixed==fixed].sort_values('days')
        b.plot(h.days.values,h.with_orbit.values,marker=marker,ms=4,lw=1.6,c=col,label=lab)
    b.axhline(c.no_orbit.iloc[0],ls='--',lw=1.4,color=T,label='No orbit')
    b.set_xticks([374,380,385.2,391,397],['374','380','385.2','391','397'])
    b.set_ylabel('Held-out RMS (μas)')
    b.set_ylim(322.,450.)
    b.set_xlabel('Trial period (days)')
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.27),ncol=2,handlelength=1.55,columnspacing=.8,fontsize=7.2)
    save(fig,'tau_rv')
def long():
    h=table('hip_visits')
    e=table('endpoint_field')
    r=table('endpoint_ranks')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.57,2.57),gridspec_kw={'width_ratios':[1.15,1.],'wspace':.39})
    tag(a,'A   Hipparcos-2 along-scan data')
    t=h.year.values
    a.axhline(0,lw=.8,c=M)
    a.errorbar(t,h.observed_uas.values/1.e3,yerr=h.sigma_uas.values/1.e3,fmt='o',color=T,
             ecolor='#A1BBB9',ms=3.1,elinewidth=.6,capsize=0,mew=.3,mec='white',label='71 scans')
    a.scatter(t,h.template_590_uas.values/1.e3,marker='x',color=C,s=14,lw=.9,label='385.2 d projection',zorder=3)
    a.set_xlabel('Julian year')
    a.set_ylabel('AL residual (mas)')
    a.set_xticks([1990,1991,1992,1993]);a.set_xlim(1989.88,1993.32)
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.26),ncol=2,columnspacing=.8,handlelength=1.)
    tag(b,'B   Rank among 80 matched stars')
    for m,col,mark,lab in [('median',T,'o','Median CCD'),('weighted',B,'s','Weighted CCD')]:
        u=e[(e.method==m)&(e.frame=='none')&(e.model=='visits')].norm.to_numpy()
        u=np.sort(u)
        v=r[(r.method==m)&(r.frame=='none')&(r.model=='visits')&(r['sample']=='all')].iloc[0]
        b.step(np.r_[0.,u],np.arange(len(u)+1)*100./len(u),color=col,lw=1.3,where='post',label=lab)
        rank=100.*np.mean(u<v.target)
        b.vlines(v.target,0,rank,color=col,lw=.9,ls=':')
        b.plot(v.target,rank,marker=mark,color=col,ms=6.0,mew=.6,mec='white')
        b.text(v.target*1.1,rank-6.4,f'{v.target:.3f}',color=col,ha='left',fontsize=7.8,fontweight='bold')
    b.set(xlim=(-.004,.235),ylim=(0,101),xlabel='Gaia departure (mas/yr)',ylabel='Smaller departures (%)')
    b.set_xticks([0,.05,.10,.15,.20])
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.26),ncol=2,columnspacing=.6,handlelength=1.1,fontsize=7.25)
    save(fig,'tau_hip')
if __name__=='__main__' and '--second' in sys.argv:
    pic();examples();target();radial();long()

def simulation():
    x=table('tau_draws').query("method=='median'")
    stats=table('tau_simulations').query("method=='median' and model=='visits' and grid==842 and injected==0").iloc[0]
    fig,(a,b)=plt.subplots(1,2,figsize=(6.62,2.38),gridspec_kw={'wspace':.33})
    tag(a,'A   Power at 385.2 days')
    tag(b,'B   Scale for the published geometry')
    for ax,key,bins,obs,label in [
         (a,'fixed',np.linspace(0,.7,36),stats.fixed,'Fraction of residual power fitted'),
         (b,'alpha',np.arange(-430.,1050.,40.),stats.alpha,'Signed semimajor axis (μas)')]:
        for r,c,l in [(0,T,'No orbit'),(590,C,'590 μas')]:
            z=x[x.injected==r][key].values
            h,_=np.histogram(z,bins=bins)
            ax.stairs(h*100./len(z),bins,fill=True,fc=c,alpha=.22)
            ax.stairs(h*100./len(z),bins,color=c,lw=1.2,label=l)
        ax.axvline(obs,c=N,ls='--',lw=1.25,label='Observed')
        ax.set_xlabel(label)
        ax.set_ylim(0,ax.get_ylim()[1]*1.10)
        ax.set_xlim(bins[0],bins[-1])
    a.set_xticks([0,.15,.30,.45,.60])
    b.set_xticks([-300,0,300,600,900])
    a.set_ylabel('Simulations per bin (%)')
    fig.legend(handles=[line(T,'No orbit'),line(C,'Published orbit'),line(N,'Observed',1.2,'--')],
               loc='upper center',bbox_to_anchor=(.51,-.13),ncol=3,handlelength=2)
    save(fig,'simulations')

if __name__=='__main__' and '--simulation' in sys.argv:
    simulation()


def exoplot():
    from target_checks import shape
    q=table('exofit_tracks')
    f=table('exofit_visits')
    x=table('exofit_summary').set_index('method')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.52,2.86),gridspec_kw={'wspace':.45,'width_ratios':[1.,1.22]})
    tag(a,'A   Fitted sky ellipses','both')
    tag(b,'B   What reaches the AL residuals')
    angle=np.linspace(0,2*np.pi,361)
    path=.59*(np.c_[np.cos(angle),np.sin(angle)]@shape().reshape(2,2))
    a.plot(*path.T,ls='--',color=C,lw=1.25)
    for key,c in [('median',T),('weighted',B)]:
        r=q[q.method==key].iloc[:]
        a.plot(r.east.values,r.north.values,color=c,lw=1.55)
        raw=f[f.method==key]
        a.scatter(raw.fitted_e.values,raw.fitted_n.values,color=c,s=4,lw=0)
        a.set_xlim(.64,-.64);a.set_ylim(-.64,.64)
        a.set_aspect('equal',adjustable='box')
        a.set_xticks([.5,0,-.5]);a.set_yticks([-.5,0,.5])
        a.set_xlabel('East (mas)');a.set_ylabel('North (mas)')
    r=f[f.method=='median']
    assert abs(x.loc['median','alpha']-.389342)<1.e-5
    y=r.base_oc.values
    z=r.visible.values
    t=r.phase.values
    b.axhline(0,color=M,lw=.85)
    b.vlines(t,z,y,color=M,alpha=.8,lw=.62)
    b.scatter(t,y,edgecolors='white',linewidths=.4,s=13,color=G,label='Observed',zorder=3)
    b.scatter(t,z,marker='x',color=T,s=18,linewidths=1.,label='ExoFit',zorder=4)
    b.set_xlim(-.025,1.025);b.set_ylim(min(y)-.10,max(y)+.27)
    b.set_xticks([0,.25,.5,.75,1.])
    b.set_ylabel('After five-parameter fit (mas)')
    b.set_xlabel('Phase from J2017.5 at 385.2 days')
    b.legend(ncol=2,loc='upper center',columnspacing=.7,handlelength=1.)
    fig.legend(handles=[line(C,'Published orbit',1.25,'--'),line(T,'ExoFit, CCD median'),line(B,'ExoFit, CCD weighted')],
               loc='upper center',bbox_to_anchor=(.5,-.09),ncol=3,columnspacing=1.65,handlelength=1.9)
    save(fig,'tau_exofit')
if __name__=='__main__' and '--exo' in sys.argv:
    exoplot()


def colour_check():
    t=table('outer_summary')
    u=table('outer_stars')
    fig,(a,b)=plt.subplots(1,2,figsize=(6.5,2.65),gridspec_kw={'wspace':.36,'width_ratios':[1.,1.15]})
    tag(a,'A   Extra gain over the affine fit','x')
    tag(b,'B   Fitted field coefficient','y')
    a.axvline(0,color=G,lw=1.,ls='--')
    a.axhspan(2.57,3.43,color=PALE,lw=0)
    for i,k in enumerate(['all','blue','red','screened','caution','orbit']):
        for j,method in enumerate(METHODS):
            r=t.query("sample==@k and reference=='old' and model=='visits' and method==@method").iloc[0]
            y=5-i+(.115 if not j else -.115)
            c=T if not j else G
            a.plot([r.lo,r.hi],[y,y],lw=1.7,c=c)
            a.plot(r['median'],y,'o' if not j else 's',color=c,mec='white',mew=.55,ms=5.6)
    a.set_yticks([5,4,3,2,1,0],['All  66','Blue  40','Red  26','Screened  30','Caution  21','Orbit  15'])
    a.set_xlabel('Held-out RMS gain (μas)')
    a.set_xlim(-38,61)
    a.set_ylim(-.52,5.56);a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
    a.legend(handles=[dot(T,'Median'),dot(G,'Weighted','s')],loc='upper center',bbox_to_anchor=(.48,-.26),ncol=2,handlelength=.85,columnspacing=1.1)
    th=table('theta').query("method=='median'").iloc[0]
    c=np.linspace(-.4,4.2,201)
    b.axhline(th.fov_unchanged,lw=1.15,ls='--',color=N)
    for k,col in [('blue',B),('red',C)]:
        g=u[u.side==k].sort_values('bp_rp')
        x=g.bp_rp.to_numpy();v=g.fov_fit.to_numpy()
        b.scatter(x,v,color=col,s=12,edgecolors='white',linewidths=.25,alpha=.88,zorder=2)
        b.plot([x.min()-.1,x.max()+.1],[np.median(v)]*2,c=col,lw=2.2)
    b.set_xlim(-.55,4.25)
    b.set_xlabel('Gaia BP − RP (mag)')
    b.set_ylabel('Per-star estimate (μas)')
    b.legend(handles=[line(N,'Fixed',1.2,'--'),line(B,'Blue median'),line(C,'Red median')],loc='upper center',
             bbox_to_anchor=(.51,-.26),ncol=3,handlelength=1.12,columnspacing=.65,fontsize=7.25)
    save(fig,'outer')
def other_control_check():
    u=table('outer_companions').query("method=='median' and external_default and not long_period")
    y=u[u.model=='visits'].copy()
    y.index=np.arange(len(y))
    fig,(a,b)=plt.subplots(1,2,figsize=(6.58,2.59),gridspec_kw={'wspace':.39,'width_ratios':[1.12,1.]})
    tag(a,'A   Published binary periods','both')
    a.axhline(1.,c=G,lw=1.,ls='--')
    for k,c,m in [('SB9',B,'o'),('ORB6',C,'s')]:
        f=y[y.kind==k]
        a.scatter(f.days.values,f.cv4.values/f.base.values,c=c,marker=m,s=23,edgecolors='white',linewidths=.45,label=k,zorder=3)
    a.set_xscale('log');a.set_yscale('log')
    a.set_ylim(.078,1.32);a.set_xlim(1.7,1850)
    a.set_yticks([.1,.2,.4,.7,1.]);a.set_yticklabels(['0.1','0.2','0.4','0.7','1.0'])
    a.yaxis.set_minor_formatter(NullFormatter())
    a.set_xticks([3,10,30,100,300,1000]);a.xaxis.set_major_formatter(ScalarFormatter())
    a.set_ylabel('RMS with / without orbit')
    a.set_xlabel('Fixed period (days)')
    a.legend(loc='lower left',ncol=1,handlelength=.9)
    tag(b,'B   HIP 17847 at 290.984 days')
    sid=table('outer_stars').query('hip_id==17847').iloc[0].source_id
    o=table('outer_visits')
    t=o[o.source_id==sid]
    assert len(t)>30
    X=t[['east','north','mu_e','mu_n','pf']].values
    A=wave(t,290.984)[0]
    obs=residual(X,(t['median']-t.median_visits_bias_uas).values)
    pred=obs-residual(np.c_[X,A],obs)
    time=t.year_offset.values+2017.5
    b.vlines(time,pred/1.e3,obs/1.e3,lw=.6,color=M)
    b.scatter(time,obs/1.e3,s=15,edgecolors='white',color=T,linewidths=.3,zorder=3,label='Data')
    b.scatter(time,pred/1.e3,s=17,marker='x',color=C,linewidths=.9,zorder=4,label='Fit')
    b.set_ylim(b.get_ylim()[0],b.get_ylim()[1]+1.6)
    b.legend(loc='upper center',ncol=2,handlelength=1.,columnspacing=1.0)
    b.set_ylabel('AL residual (mas)')
    b.set_xlabel('Barycentric Julian year')
    b.set_xticks([2015,2016,2017,2018,2019,2020])
    save(fig,'outer_controls')
if __name__=='__main__' and '--outer' in sys.argv:
    colour_check();other_control_check()


def longplot():
    r=table('long_trial').set_index('method')
    d=table('long_track',I/'prior')
    obs=table('proper_motion',I/'prior')
    f=table('long_gaia').query("method=='median'")
    h=table('long_hip')
    from long_trial import projection
    w=table('nominal',I/'prior').iloc[0]
    fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.56),gridspec_kw={'width_ratios':[1.,1.32],'wspace':.43})
    tag(a,'A   Trial reflex orbit','both')
    a.plot(d.east.values,d.north.values,c=M,lw=1.4,zorder=1)
    for data,col,mk,lab in [(h,B,'s','Hipparcos'),(f,T,'o','Gaia DR4')]:
        v=projection(w,data.year.values)
        a.scatter(v[:,0],v[:,1],c=col,s=9,marker=mk,lw=.25,edgecolors='white',label=lab,zorder=3)
    a.scatter(0.,0.,marker='+',s=45,c=N,lw=1.)
    a.set_xlim(.19,-.19);a.set_ylim(-.19,.19)
    a.set_xticks([.15,0,-.15]);a.set_yticks([-.15,0,.15]);a.set_aspect('equal')
    a.set_xlabel('East (mas)');a.set_ylabel('North (mas)')
    a.legend(loc='upper center',bbox_to_anchor=(.50,-.28),ncol=2,handlelength=.75,columnspacing=.78,markerscale=1.7)
    tag(b,'B   Gaia proper-motion departures','both')
    b.axvline(0,color=G,lw=.8);b.axhline(0,color=G,lw=.8)
    markers=[(r.loc['median','original_gaia_e'],r.loc['median','original_gaia_n'],T,'o','CCD median'),
             (r.loc['weighted','original_gaia_e'],r.loc['weighted','original_gaia_n'],B,'s','Weighted'),
             (obs.observed.values[2],obs.observed.values[3],G,'^','Catalogue'),
             (r.loc['median','difference_gaia_e'],r.loc['median','difference_gaia_n'],C,'D','Trial')]
    for x,y,col,mk,k in markers:
        b.annotate('',xy=(x,y),xytext=(0,0),arrowprops=dict(arrowstyle='-',color=col,lw=1.4,alpha=.76,shrinkB=2.,shrinkA=0))
        b.scatter([x],[y],s=37,marker=mk,color=col,linewidths=.55,edgecolors='white',label=k,zorder=4)
    b.set_xlim(-.095,.125);b.set_ylim(-.028,.13);b.set_aspect('equal',adjustable='box')
    b.set_xticks([-.05,0,.05,.10]);b.set_yticks([0,.05,.10])
    b.set_xlabel('East (mas/yr)');b.set_ylabel('North (mas/yr)')
    b.legend(loc='upper center',bbox_to_anchor=(.50,-.28),ncol=2,handlelength=1.,columnspacing=.95)
    save(fig,'long_trial')

if __name__=='__main__' and '--long' in sys.argv:
    longplot()


def brightness_plot():
    a=table('brightness_stars').query("side=='faint'")
    b=table('captest_stars')
    fig,axes=plt.subplots(1,2,figsize=(6.55,2.42),sharex=True,sharey=True,gridspec_kw={'wspace':.12})
    for ax,d,title in zip(axes,[a,b],['A   Original colour band','B   Independent colour bands']):
        tag(ax,title+'  ('+str(len(d))+')')
        ax.axhline(0,lw=.8,color=N)
        x=d.phot_g_mean_mag.values
        y=(d.cv_raw-d.cv_visits).values
        z=(d.cv_raw-d.cv_capped).values
        ax.vlines(x,y,z,linewidth=.68,color=M,zorder=1)
        ax.scatter(x,y,color=C,marker='^',s=19,edgecolors='white',lw=.25,zorder=2)
        ax.scatter(x,z,color=T,marker='o',s=18,edgecolors='white',lw=.32,zorder=3)
        ax.set_xlim(3.80,4.32)
        ax.set_xticks([3.85,3.95,4.05,4.15,4.25])
        ax.set_xlabel('Gaia DR4 '+r'$G$'+' (mag)')
        ax.margins(y=.075)
    axes[0].set_ylabel('Gain over raw visits (μas)')
    fig.legend(handles=[dot(C,'Linear extrapolation','^'),dot(T,'Brightness fixed at G = 3.81')],
               loc='upper center',bbox_to_anchor=(.52,-.11),ncol=2,handlelength=1.,columnspacing=2.)
    save(fig,'brightness')
if __name__=='__main__' and '--brightness' in sys.argv:
    brightness_plot()


def rv_controls():
    data=table('rv_hosts').query("method=='median' and baseline=='five' and source=='archive'")
    u=data.query("model=='capped'").sort_values('asini_uas').reset_index(drop=True)
    assert len(u)==12 and u.hip_id.nunique()==9
    v=data.query("model=='raw'").set_index('label').loc[u.label]
    fig,(a,b)=plt.subplots(1,2,figsize=(6.08,2.79),gridspec_kw={'wspace':.37,'width_ratios':[1.,1.05]})
    tag(a,'A   RV ephemerides','x')
    y=np.arange(len(u))
    names=[s.replace('ups ','υ ').replace('tau ','τ ') for s in u.label]
    a.set_yticks(y)
    a.set_yticklabels(names,fontsize=7.3)
    a.axvline(0,color=G,lw=.8)
    a.hlines(y,u.lo.values,u.hi.values,linewidth=1.15,color=T)
    a.scatter(u.gain.values,y,s=16,color=T,marker='o',edgecolors='white',lw=.35,zorder=4)
    a.scatter(v.gain.values,y+.16,s=13,color=C,marker='^',lw=0,zorder=3)
    a.set_xlabel('Gain from orbit (μas)')
    a.set_xlim(-110,191)
    a.set_xticks([-100,-50,0,50,100,150])
    a.set_ylim(-.65,11.8)
    a.legend(handles=[dot(C,'Raw','^'),dot(T,'Capped')],loc='upper center',
             bbox_to_anchor=(.48,-.23),ncol=2,columnspacing=.95,handlelength=1.)
    tag(b,'B   υ And d at 1,276 days')
    z=u[u.hip_id.eq(7513)&u.label.eq('ups And d')].iloc[0]
    t=table('captest_visits')
    t=t.loc[t.source_id==z.source_id]
    X=t[BASIS].values
    V=kepler(t,z.period_d,z.e,z.tperi)
    r=residual(X,(t['median']-t.median_capped_bias_uas).values)
    fit=r-residual(np.c_[X,V],r)
    close(rms(fit),z.rms_signal)
    x=t.year_offset.values+2017.5
    b.axhline(0,lw=.75,color=G)
    b.vlines(x,r,fit,color=M,lw=.72)
    b.scatter(x,r,s=17,color=T,marker='o',edgecolors='white',lw=.3,zorder=3,label='Observed')
    b.scatter(x,fit,s=19,color=C,marker='x',lw=.92,zorder=4,label='Fitted')
    b.set_xlabel('Barycentric Julian year')
    b.set_ylabel('AL residual (μas)')
    b.set_xticks(range(2015,2021))
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.23),ncol=2,handlelength=1.,columnspacing=1.)
    save(fig,'rv_hosts')
if __name__=='__main__' and '--rv-hosts' in sys.argv:
    rv_controls()


def host_plot():
    q=table('host_refits').query("method=='median'")
    v=q.pivot(index='source_id',columns='model',values='cv')
    t=table('comparison_stars').query("method=='median'").set_index('source_id').loc[v.index]
    t=t.copy()
    t['tier']=t.tier.replace('screened_RV','screened')
    assert len(t)==124 and set(t.batch)=={'adjacent','outer','original'}
    y=v.visits-v.screened_visits
    fig,a=plt.subplots(figsize=(6.55,1.42))
    a.axvspan(.545,1.545,lw=0,color=PALE)
    a.axhline(0,lw=.85,color=G)
    a.grid(axis='y')
    for k,col,mark,title in [('screened',T,'o','Screened'),('caution',C,'^','Caution'),('orbit',B,'s','Orbit')]:
        mask=t.tier.eq(k)
        a.scatter(t.loc[mask,'color'].values,y.loc[mask].values,s=17,marker=mark,color=col,edgecolors='white',
                  lw=.36,zorder=3,label=title)
    a.set_ylabel('RMS gain (μas)')
    a.set_yticks([-150,-100,-50,0,50])
    a.set_ylim(-161,63)
    a.set_xlabel('Gaia DR4 BP − RP (mag)')
    a.legend(loc='upper right',ncol=1,handlelength=1.,labelspacing=.32,bbox_to_anchor=(1.178,1.))
    save(fig,'host_training')
if __name__=='__main__' and '--hosts' in sys.argv:
    host_plot()

