"""Supplemental figures in vector form. No external fonts or network calls."""
from envelope import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from hipparcos import records,weighted
from sensitivity_joint import track,P,S,PHI
N='#163750';T='#006F67';C='#B24B28';B='#345CA3';G='#536E81';L='#D6E1E6';M='#91A7B4'
PALE='#EAF3F2';ROSE='#F9EEE8'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.6,'axes.labelsize':8.7,'axes.labelpad':3.6,
    'axes.edgecolor':'#8197A5','axes.labelcolor':N,'axes.linewidth':.65,'axes.titlepad':9,
    'axes.titlesize':9.4,'axes.titleweight':'bold','text.color':N,
    'xtick.color':N,'ytick.color':N,'xtick.labelsize':7.9,'ytick.labelsize':8.,
    'legend.fontsize':7.6,'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,
    'grid.color':L,'grid.linewidth':.55,'lines.linewidth':1.55,'xtick.major.size':3,'ytick.major.size':3,
    'axes.axisbelow':True,'mathtext.fontset':'dejavusans','axes.spines.top':False,
    'axes.spines.right':False,'legend.handletextpad':.45,'legend.borderaxespad':.25})
F=R/'figures'
def tag(a,s,axis='y'):
    a.set_title(s,loc='left',color=N)
    a.grid(axis=axis)
def finish(fig,name):
    F.mkdir(exist_ok=True)
    fig.savefig(F/(name+'.pdf'),bbox_inches='tight',pad_inches=.05,metadata={'Title':name.replace('_',' '),'Creator':'Matplotlib','CreationDate':None})
    plt.close(fig)
def period(a):
    a.axvline(DAYS,color=M,ls=':',lw=1.,zorder=1)
    a.set_xlim(GRID[0]-.32,GRID[-1]+.32)
    a.set_xticks([373.6,379.4,385.2,391.,396.8])
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,_:'%g'%x))
    a.set_xlabel('Orbital period (days)')
def geo():
    d,_=get()
    X=d[PAR[:4]].values
    J=np.linalg.qr(X)[0]
    U=np.eye(len(d))-J@J.T
    pf=U@d.pf.values
    pp=np.unique(np.r_[np.linspace(331,440,437),DAYS])
    A=U@wave(d,pp)
    t=A@projected(48,60,311)
    eta=(t@pf)**2/((pf@pf)*np.sum(t**2,axis=1))
    Q=np.linalg.qr(A)[0]
    closest=np.sum((Q.transpose(0,2,1)@pf)**2,axis=1)/(pf@pf)
    assert np.all(closest>=eta-1.e-8)
    check(eta[pp==DAYS],.425503287154087)
    check(closest[pp==DAYS],.911872331143544)
    save('parallax_curve',dict(days=pp,same_angles=eta,best_angles=closest))
    f,(a,b)=plt.subplots(1,2,figsize=(7.35,2.65),gridspec_kw=dict(wspace=.335))
    tag(a,'A   Orbit power removed by parallax')
    for p in [365.25,DAYS]:a.axvline(p,ls=':',lw=.95,color=M)
    for series,color,title in [(closest,T,'Closest projected orbit'),(eta,C,'Reported angles')]:
        a.plot(pp,100*series,c=color,label=title)
        for p in [365.25,DAYS]:a.plot([p],[100*series[pp==p][0]],'o',ms=4.9,mec='white',mew=.7,c=color)
    a.set(xlim=(330,440),ylim=(-1,106),xticks=[335,365.25,385.2,410,435],yticks=[0,25,50,75,100],
          xlabel='Orbital period (days)',ylabel='Fraction of power (%)')
    a.set_xticklabels(['335','365.25','385.2','410','435'])
    a.legend(loc='lower right',facecolor='white',framealpha=.93,frameon=True,edgecolor='none',fontsize=7.2)
    a.text(388,93,'91.2%',color=T,fontsize=8.1,fontweight='bold')
    a.text(388,46,'42.6%',color=C,fontsize=8.1,fontweight='bold')
    z=read('rv_band')
    ref=z.query("case=='standard'")
    all=z.groupby('days').K95
    tag(b,'B   Pointwise Lick velocity bounds')
    period(b)
    b.fill_between(GRID,all.min().values,all.max().values,color='#CBE3E1',lw=0,label='Six reductions')
    b.plot(GRID,ref.K95.values,color=T,label='Standard bound')
    b.plot(GRID,ref.K.values,color=B,ls='--',label='Fitted amplitude')
    b.axhline(5.,lw=1.3,color=C)
    b.text(374.2,5.14,'Velocity ceiling in the orbit test',color=C,fontsize=7.45)
    b.scatter([DAYS],[ref[ref.days==DAYS].K95.iloc[0]],s=25,color=T,ec='white',lw=.6,zorder=5)
    b.text(385.9,1.97,'2.20',color=T,fontweight='bold')
    b.set(ylim=(-.1,5.65),yticks=range(6),ylabel='Velocity semiamplitude (m/s)')
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.245),ncol=2,columnspacing=1.1,fontsize=7.2)
    a.get_legend().remove()
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.245),ncol=1,fontsize=7.2)
    finish(f,'parallax_velocity')
def profiles():
    c=read('calibrations').set_index('tag')
    z=read('profiles')
    f,(a,b)=plt.subplots(1,2,figsize=(7.35,2.77),gridspec_kw=dict(wspace=.29))
    for ax,label,k in zip((a,b),('A   Median CCDs','B   Weighted CCDs'),TAGS):
        tag(ax,label);period(ax)
        ax.axhspan(-10,0,lw=0,color=PALE)
        ax.axhline(0,lw=1,color=G)
        ax.set_ylim((-11,88) if ax is a else (-11,149))
        for alpha,col in [(590,C),(350,T)]:
            q=z.query('tag==@k and K_limit==5 and alpha==@alpha')
            v=q.upper.values-c.loc[k].no_orbit
            ax.plot(GRID,v,color=col)
            ax.plot([DAYS],[v[116]],'o',ms=5.2,mew=.8,mec='white',color=col)
            j=np.argmin(v)
            ax.plot([GRID[j]],[v[j]],'D',ms=4.7,mew=.7,mec='white',color=col)
            ax.text(384.35,v[116]+(9.0 if ax is a and alpha==350 else 4.8),f'{alpha} μas',fontsize=8.,color=col,ha='right',fontweight='bold')
        if ax is a:ax.set_ylabel('Change in prediction RMS (μas)')
        else:ax.set_yticks([0,30,60,90,120,150])
    finish(f,'period_cost')
def offsets():
    sel=read('bounds').query('alpha==590 and K_limit==5 and half_width==11.6').set_index('tag')
    f,(a,b)=plt.subplots(1,2,figsize=(7.15,2.84),gridspec_kw={'wspace':.38,'width_ratios':[1.,1.05]})
    tag(a,'A   Changing the calibration','x')
    yy=['raw','old','visits','drop_orbits','screened_visits','orbit_visits','visits_K35','visits_freeAL']
    rule=['Uncorrected','Affine','All 58','Omit hosts','Screened','Fit templates','Harmonics','Free offset']
    a.axvline(0,lw=1,c=G)
    a.axhspan(1.56,2.44,color=PALE,lw=0)
    for j,name in enumerate(yy):
        m,w=[sel.loc[method+'_'+name].upper_excess for method in ('median','weighted')]
        a.plot([m,w],[j,j],color='#B2C5CB',lw=1.6)
        a.plot([m],[j],'o',color=T,ms=5)
        a.plot([w],[j],'D',color=C,ms=4)
    a.set(yticks=np.arange(len(yy)),yticklabels=rule,xlim=(-38,34),ylim=(7.55,-.6),xticks=[-30,-15,0,15,30],
          xlabel='Change in prediction RMS (μas)')
    a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)
    q=read('offset_profile')
    point=read('offset_point').query("loss_stars=='all'").set_index('method')
    exact=read('offset_bounds').query("rule=='partial' and alpha==590").set_index('method')
    tag(b,'B   Allowing a residual offset')
    b.axhline(0,color=G,lw=1.)
    b.axhspan(-20,0,lw=0,color=PALE)
    for name,col,style in [('median',T,'o'),('weighted',C,'D')]:
        x=q[q.method==name]
        bx=point.loc[name].fraction
        by=exact.loc[name].high_change
        b.plot(x.fraction.values,x.high_change.values,color=col)
        b.plot([bx],[by],style,ms=6,mfc=col,mec='white',mew=.7,label=name.title())
        b.text(bx+.04,by+1.2 if name=='median' else by+2.1,f'λ = {bx:.2f}',color=col,fontsize=7.6,fontweight='bold')
    b.set(xlim=(-.035,1.035),xticks=[0,.25,.5,.75,1.],ylim=(-17,32),yticks=[-10,0,10,20,30],
          xlabel='Fraction of fitted offset retained, λ',ylabel='Change in prediction RMS (μas)')
    b.legend(loc='lower left',ncol=1,handlelength=1.0,fontsize=7.,frameon=True,edgecolor='none',framealpha=.91)
    finish(f,'offset_choice')
def missions():
    q=read('hip_profiles')
    f,(a,b)=plt.subplots(1,2,figsize=(7.35,2.79),gridspec_kw={'wspace':.36})
    tag(a,'A   Hipparcos alone at 590 μas')
    period(a)
    a.axhline(0,lw=1,color=G)
    for key,col,label in [('global',B,'Global χ²'),('group',C,'Grouped score')]:
        x=q[(q.fit==key)&(q.alpha==590)]
        a.plot(x.days.values,x.delta_high.values,color=col,label=label)
    a.set_ylabel('Change in standardized sum of squares')
    a.set_ylim(-.7,3.45)
    a.legend(loc='upper left',ncol=2,handlelength=1.2,columnspacing=.9,fontsize=7.15)
    tag(b,'B   A common face-on track')
    d,_=get()
    h=records()
    L=operator(d,'base')
    H,v,factor=weighted(h,'group')
    z=track(d,P,S,PHI)@L.T
    z2=track(h,P,S,PHI)@H.T
    e=d.median_visits_held.values
    b.fill_between([-12,0],[-6,-6],[0,0],color='#D2E7E0',lw=0)
    b.axvline(0,lw=1.,c=G);b.axhline(0,lw=1.,c=G)
    counts=[]
    for radius,col in [(590,C),(350,T)]:
        x=np.sqrt(np.mean((e-radius*z)**2,axis=1))-rms(e)
        y=factor*(np.mean((v-radius*z2)**2,axis=1)-rms(v)**2)
        k=(x<0)&(y<0)
        visible=(x<60)&(y<28)
        b.scatter(x[visible],y[visible],s=3.6,color=col,alpha=.34,lw=0,label=str(radius)+' μas')
        b.scatter(x[k],y[k],s=6,color=N,alpha=.94,lw=0)
        counts.append(k.sum())
    assert counts==[0,12]
    b.set(xlim=(-12,60),ylim=(-6,28),xticks=[-10,0,15,30,45,60],yticks=[-5,0,5,10,15,20,25],
          xlabel='Gaia change in prediction RMS (μas)',ylabel='Hipparcos change in grouped score')
    b.annotate('12 trials',xy=(-3.,-1.),xytext=(8,-4.1),fontsize=7.6,color=N,fontweight='bold',bbox=dict(fc='white',ec='none',alpha=.96,pad=1.5),
               arrowprops={'arrowstyle':'-','color':G,'lw':.8})
    b.legend(handles=[Line2D([],[],marker='o',color=c,ls='none',markersize=4.7,label=lab)
              for lab,c in [('590 μas',C),('350 μas',T)]],loc='upper left',ncol=2,handlelength=.9,frameon=True,framealpha=.94,edgecolor='none',fontsize=7.1)
    finish(f,'mission_pair')
def detection():
    q=read('detection').query("hip_noise=='block' and tag=='median_visits'")
    fig,(a,b)=plt.subplots(1,2,figsize=(6.7,2.48),gridspec_kw=dict(wspace=.16))
    for ax,size,lab in [(a,590,'A   590 μas'),(b,350,'B   350 μas')]:
        tag(ax,lab,'x')
        cols=['any_both','gaia_selected_both','all_three']
        for inj,delta,col,label in [(False,-.15,G,'No injection'),(True,.15,T,'Orbit added')]:
            x=q[(q.alpha==size)&(q.injected==inj)].iloc[0]
            y=np.arange(3)+delta
            vals=np.array([x[z]/100. for z in cols])
            ax.barh(y,vals,color=col,height=.238,label=label)
            for z,w in zip(y,vals):
                ax.text(w+2 if w<80 else w-2,z,('%.2f'%w) if w<1. else ('%.1f'%w),ha='left' if w<80 else 'right',
                        va='center',fontsize=7.35,fontweight='bold',color=col if w<80 else 'white')
        ax.set(xlim=(0,101),xticks=[0,25,50,75,100],xlabel='Trials with improvement (%)',yticks=np.arange(3),ylim=(2.44,-.48))
        ax.set_yticklabels(['Any common\ntrack','Gaia chooses\nthe orbit','Both Gaia reductions\nand Hipparcos'] if ax is a else [])
        ax.tick_params(axis='y',length=0)
    a.legend(loc='upper center',bbox_to_anchor=(1.06,-.255),ncol=2)
    finish(fig,'simulation')
if __name__=='__main__':
    import sys
    choices={'geometry':geo,'profiles':profiles,'offsets':offsets,'missions':missions,'detection':detection}
    for name in (sys.argv[1:] or choices):
        choices[name]()
        print('Figure',name,'complete',flush=True)
