"""Four two-column Letter figures using the supplied Type IIn style."""
import os
os.environ.setdefault('SOURCE_DATE_EPOCH', '1798588800')

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import numpy as np

import plot_style_iin as ps
from delays import locus
from measure import DA, HCC, ROOT, SCALE, WINDOWS, interp, read, result
from thermal import DAY, D0, R0, c, grid, pub, radius, rsub, shock, unit

ps.apply_style(paper=True, columns=2)
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)
blue, teal, amber, coral, violet, slate = ps.PALETTE
FC, FM = ps.FILTER_COLORS, ps.FILTER_MARKERS
pal = {DA:blue, HCC:teal}
mark = {DA:'o', HCC:'^'}
sn = {DA:'SN 2015da', HCC:'SN 2017hcc'}
infrared = read('clock').query('band=="W1" and source=="forced"').set_index('name')
lw = dict(labelspacing=.22, handletextpad=.4, handlelength=1.6, borderaxespad=.35,
          columnspacing=.8, borderpad=.22)


def new(rows, cols, height, **kwargs):
    fig, axs = plt.subplots(rows, cols, figsize=(7.,height),
                            constrained_layout=True, **kwargs)
    fig.get_layout_engine().set(w_pad=.036,h_pad=.035,wspace=.024,hspace=.045)
    return fig, axs


def style(ax, letter, title, ylab, xlab='Rest-frame day', xticks=None, yticks=None):
    ps.set_plotparams(ax,xticks=xticks,yticks=yticks)
    ps.label_panel(ax, '('+letter+')', x=.0, y=1.034, va='bottom')
    ax.set_title(title,pad=4.)
    ax.set_xlabel(xlab,labelpad=2.)
    ax.set_ylabel(ylab,labelpad=2.)


def component(key):
    return dict(color=ps.COMPONENT_COLORS[key],ls=ps.COMPONENT_LINESTYLES[key])


def key(ax, loc='upper right', **kwargs):
    return ax.legend(loc=loc, **{**lw,**kwargs})


def done(fig, filename, title):
    fig.savefig(FIG/(filename+'.pdf'),metadata={'Title':title,'Creator':'Matplotlib'})
    plt.close(fig)


def optical():
    fig, axs = new(2,2,4.74)
    for i, n in enumerate(sn):
        ax=axs[0,i]
        for a,b in WINDOWS:
            ax.axvspan(a,b,color=FC['RP'],alpha=.08,lw=0)
        v=result('rp_absolute').query('name==@n and 40<t<980')
        w=result('window_fluxes').query('name==@n')
        rp=ax.errorbar(v.t,v.F14,v.se14,fmt=FM['RP'],color=FC['RP'],
                       alpha=.6,lw=.7,ms=3,capsize=0,label='RP transit')
        ax.hlines(w.F14,w.start,w.end,color=FC['RP'],lw=1.6)
        med,=ax.plot(w.t,w.F14,'o',color=FC['RP'],ms=5.5,mec='white',mew=.55,
                     label='RP median',zorder=6)
        if n==DA:
            ground=result('Tartaglia_rest')
            x,y=ground.t,ground.L41*(w.F14.iloc[0]/w.L41.iloc[0])
            ax.set(xlim=(158,980),ylim=(-2.5,45.5))
        else:
            ground=result('ground_hcc')
            x,y=ground.t,ground.F14
            ax.set_yscale('asinh',linear_width=1.8)
            ax.set(xlim=(10,835),ylim=(-2.35,46.))
            vals=[-2,0,2,5,10,20,40]
            ax.set_yticks(vals,[str(x) for x in vals])
            ax.yaxis.set_minor_locator(NullLocator())
        p,=ax.plot(x,y,'s',ms=3.75,mew=.85,mec=blue,mfc='white',
                   label='Tartaglia et al.' if n==DA else 'NTT, scaled',zorder=4)
        handles=[rp,med,p]
        if n==HCC:
            m=result('MUSE_injection').iloc[0]
            star,=ax.plot(m.t,m.F14,'*',ms=8.6,mec=slate,mew=.6,mfc=amber,
                          label='VLT/MUSE',zorder=8)
            handles.append(star)
        key(ax,handles=handles,handlelength=1.1,
            loc='upper right' if n==DA else 'upper left',
            **({} if n==DA else {'bbox_to_anchor':(.20,1.)}))
        style(ax,'ab'[i],sn[n]+r'  H$\alpha$ blend',
              r'$F_{\rm blend}$ ($10^{-14}$ erg s$^{-1}$ cm$^{-2}$)',xticks=(200,50))
    ax=axs[1,0]
    clock=infrared.loc[DA]
    ax.axvspan(clock.a,clock.b,color=FC['W1'],alpha=.10,lw=0.)
    dates=[clock.a,clock.b]
    p=result('paired_rp_visits').query('290<t<650')
    for field,comp,lab,marker,err in [
        ('G','G_total',r'Total $G$',FM['G'],p.eg),
        ('other','G_minus_blend',r'$G$ minus blend','o',np.hypot(p.eg,p.eblend)),
        ('blend','Halpha',r'H$\alpha$ blend',FM['RP'],p.eblend)]:
        y=p[field]/1000
        ax.errorbar(p.t,y,yerr=err/1000,marker=marker,**component(comp),
                    capsize=1.3,label=lab,elinewidth=.8,ms=4.1)
        ax.plot(dates,np.interp(dates,p.t,y),'o',ms=4.9,
                mec=ps.COMPONENT_COLORS[comp],mew=1.1,mfc='white',zorder=6)
    ax.set(xlim=(291,640),ylim=(0,2.88))
    style(ax,'c','SN 2015da  '+r'$G$ counts',r'Rate ($10^3$ e$^-$ s$^{-1}$)',
          xticks=(50,10),yticks=(.5,.1))
    key(ax)
    ax=axs[1,1]
    ax.axhline(0,color=slate,lw=.9)
    for j,n in enumerate(sn):
        s=result('screen').query('name==@n and a==245 and b==610 and RV==3.1 and law=="wind"').iloc[0]
        v=result('nearest_colours').query('name==@n').iloc[0]
        for offset, value, err, fill in [(-.16,s.dgi,s.e_gi,blue), (0.,v.change,v.e,'white')]:
            ax.errorbar(j+offset,value,err,fmt='o',color=blue,mfc=fill,ms=5.,capsize=2.3,lw=1.)
        ax.plot(j+.16,s.pred_dgi,'D',ms=4.7,color=coral)
    handles=[Line2D([],[],ls='none',marker=marker,ms=4.6,color=col,mfc=fill,label=lab)
             for marker,col,fill,lab in [('o',blue,blue,'Days 245 to 610'),
                                         ('o',blue,'white','Nearest pairs'),
                                         ('D',coral,coral,'Wind + screen')]]
    ax.set(xlim=(-.48,1.48),ylim=(-.89,1.52),xticks=[0,1],xticklabels=sn.values())
    style(ax,'d','Extinction test',r'Change in $g-i$ (mag)','',yticks=(.5,.1))
    ax.xaxis.set_minor_locator(NullLocator())
    key(ax,'upper left',handles=handles,handlelength=1.1)
    done(fig,'optical','Absolute blend flux, simultaneous Gaia counts and optical color')


def rise():
    fig,axs=new(1,3,2.43,gridspec_kw={'width_ratios':[1.,1.,1.06]})
    test=axs[2]
    test.axhline(1,color=slate,ls='--',lw=.95)
    test.axvline(150,color=slate,ls=':',lw=.9)
    for i,n in enumerate(sn):
        clock=infrared.loc[n]
        ax=axs[i]
        ax.axvspan(clock.a,clock.b,color=FC['W1'],alpha=.10,lw=0.)
        g,W,_,_=interp(n,'G',[clock.a,clock.b])
        ref=(W@g.f.values)[0]
        # Include endpoints before transforming to the logarithmic plotting axis.
        knots=np.sort(np.r_[g.t.values,clock.a,clock.b])
        ax.plot(knots,np.interp(knots,g.t,g.f)/ref,color=FC['G'],lw=1.)
        ax.errorbar(g.t,g.f/ref,g.e/ref,fmt=FM['G'],color=FC['G'],capsize=0,ms=3.7,
                    elinewidth=.83,label='$G$')
        ax.plot([clock.a,clock.b],W@g.f.values/ref,'o',ms=4.75,mec=FC['G'],mew=1.,
                mfc='white',zorder=8)
        for band in ['W1','W2']:
            z=read('clock_chronology').query('name==@n and band==@band and phase>40')
            ax.errorbar(z.phase,z.f,np.hypot(z.e,.05*SCALE*z.f),color=FC[band],
                        marker=FM[band],ms=4.,lw=1.1,elinewidth=.86,capsize=1.5,label=band)
        ax.set(yscale='log',xlim=(125,910) if n==DA else (35,825),ylim=(.0101,13.2))
        vals=[.02,.05,.1,.2,.5,1,2,5,10]
        ax.set_yticks(vals,[f'{x:g}' for x in vals] if i==0 else [])
        style(ax,'ab'[i],sn[n],'Normalized flux' if i==0 else '',xticks=(200,50))
        key(ax,'lower left',handlelength=1.1)
        d=np.arange(0.,231.)
        ratio=(clock.a-d)/(clock.b-d)
        test.fill_between(d,clock.minR*ratio,clock.maxR*ratio,color=pal[n],alpha=.17,lw=0)
        test.plot(d,clock.R*ratio,c=pal[n],ls='-' if not i else '-.',lw=1.45,label=sn[n])
        test.plot(150,clock.R/clock.M150,marker=mark[n],ms=5.7,c=pal[n],mec='white',mew=.55)
    test.set(xlim=(0,230),ylim=(.16,1.71))
    style(test,'c','Shell test',r'W1 rise / $M(d)$',r'Fading onset $d$ (day)',xticks=(50,10),yticks=(.3,.1))
    test.set_yticks([.4,.7,1.,1.3,1.6])
    key(test,'lower left',handlelength=1.3)
    done(fig,'echo','NEOWISE and Gaia during the rise, and the complete-shell bound')


def dust():
    fig,axs=new(2,2,4.76)
    ax=axs[0,0]
    t=np.linspace(140.,1260.,300)
    ax.axhspan(rsub(D0,1800.)/R0,rsub(D0,1500.)/R0,color=amber,alpha=.19,lw=0.)
    ax.text(677.,5.69,'Grey sublimation at peak',ha='center',va='center')
    ax.plot(t,shock(t)/R0,ls='--',color=slate,label='Shock')
    ax.plot(t,radius(t,2300.)/R0,ls='-.',color=coral,label='Ejecta')
    for d,marker,col,ls in [(D0,'o',blue,'-'),(34.8,'s',teal,':')]:
        z=result('radii').query('name==@DA and D==@d and extra_W2==0')
        ax.plot(z.t,z.R16,marker=marker,ls=ls,color=col,mfc='white',mew=1.1,ms=4.3,
                label=r'$R_{\rm BB}$, '+str(d)+' Mpc')
    ax.set(xlim=(100,1310),ylim=(0,8.36))
    style(ax,'a','SN 2015da  radii',r'Radius ($10^{16}$ cm)',xticks=(200,50),yticks=(2,.5))
    key(ax,'upper left',ncols=2,handlelength=1.45,columnspacing=.95,labelspacing=.1)
    ax=axs[0,1]
    (a,ya,_),(b,yb,_)=pub(DA)[1:3]
    tab=result('echo_colour').query('D==53.2 and d==150 and peak_multiple==1 and star==10000')
    grey=tab.query('mat=="grey" and cap==1800').max_echo_W1.item()
    ax.axhline(yb[0],color=slate,ls='--',lw=1.15)
    ax.axhline(grey,color=slate,ls=':',lw=1.3)
    ax.text(.0095,yb[0]+.12,'Observed W1',va='bottom')
    ax.text(.0095,grey-.1,'Grey limit',va='top')
    for mat,T,col,marker,ls,lab in [('Gra',1800.,violet,'s','-','Graphite'),
                                     ('Sil',1500.,teal,'^','-.','Silicate')]:
        z=tab[(tab.mat==mat)&(tab.cap==T)]
        ax.plot(z['size'],z.max_echo_W1,ls=ls,color=col,marker=marker,ms=4.5,label=lab)
    ax.set(xscale='log',xlim=(.008,1.34),ylim=(.9,5.22))
    ax.set_xticks([.01,.1,1.],['0.01','0.1','1'])
    style(ax,'b','Echo color at day 518','W1 ceiling (mJy)',r'Grain radius ($\mu$m)',yticks=(1,.25))
    key(ax,'lower center',ncols=2,handlelength=1.45)
    ax=axs[1,0]
    D=np.linspace(28,69,351)
    disk=(radius(b,2300.)/R0*D0/D)**2
    tt,u,_=grid(DA)
    for T,col,marker in [(1800.,blue,'o'),(1500.,coral,'s')]:
        lum=unit(DA,T)
        area=lum[1]*disk/yb[1]
        combined=np.interp(np.minimum(lum[0],yb[0]/disk),u[0],u[1])*disk/yb[1]
        ax.plot(D,area,lw=1.35,color=col,ls=':')
        ax.plot(D,combined,lw=1.45,color=col,label=f'{T:g} K')
        for dm in [34.8,53.2]:
            ax.plot(dm,np.interp(dm,D,combined),marker=marker,ms=5.,mew=.55,
                    color=col,mec='white',zorder=5)
    ax.axhline(1.,color=slate,lw=.9,ls='--')
    for d in [34.8,53.2]:
        ax.axvline(d,color=slate,lw=.8,ls=':')
        ax.text(d+.48,1.07,str(d),color=slate)
    ax.set(xlim=(28,69),ylim=(0,1.45))
    style(ax,'c','Compact dust at day 518','Maximum W2 fraction','Luminosity distance (Mpc)',
          xticks=(10,2),yticks=(.25,.05))
    key(ax,handlelength=1.3)
    ax=axs[1,1]
    T=np.arange(1200.,2002.,2.)
    Tlong=1800.*np.sqrt(rsub(D0,1800.)/(c*100*DAY*(a-150.)/2.))
    ratio=locus('grey',.1)
    k,h=ratio(Tlong),ratio(T)
    low=np.maximum(0.,(yb[0]-k*yb[1])/(1.-k/h)-ya[0])/yb[0]
    def upper(v):
        return np.interp(T,tt,u[0])*(radius(b,v)/R0)**2/yb[0]
    hi=upper(2300.)
    ax.fill_between(T,upper(2100.),upper(2500.),color=blue,lw=0,alpha=.15)
    ax.fill_between(T,low,hi,where=hi>low,color=teal,alpha=.24,lw=0)
    ax.plot(T,hi,color=blue,label='Area limit')
    ax.plot(T,low,color=coral,ls='--',label='Color requirement')
    vals=[np.interp(1800.,T,y) for y in (low,hi)]
    ax.plot([1800.,1800.],vals,'o-',color=teal,ms=4.7,lw=1.8,mec='white',mew=.5)
    ax.set(xlim=(1200.,2012.),ylim=(0.,1.))
    style(ax,'d','Echo and compact dust','Compact W1 fraction','Temperature ceiling (K)',
          xticks=(200,50),yticks=(.2,.05))
    key(ax,'lower right')
    done(fig,'dust','Distances, grain properties, and the area available to compact dust')


def examples():
    data=result('example_curves')
    fig,axs=new(1,2,2.31)
    for i,band in enumerate(['W1','W2']):
        ax=axs[i]
        e=data.query('band==@band and run==36').sort_values('t')
        m=data.query('band==@band and run==40').sort_values('t')
        assert len(e)==len(m)==19
        np.testing.assert_allclose(e[['t','flux','sigma']],m[['t','flux','sigma']])
        np.testing.assert_allclose(m['echo']+m.compact,m.model,atol=1.e-8)
        # Draw only the sampled predictions. The dotted compact line connects
        # post-onset visits only, to avoid an artificial early rise.
        ax.plot(e.t,e.model,**component('echo_only'),lw=2.25,label='Echo alone',zorder=3)
        ax.plot(m.t,m.model,**component('mixed_total'),lw=1.45,label='Mixed total',zorder=4)
        ax.plot(m.t,m.echo,**component('echo'),lw=1.45,label='Echo in mix',zorder=2)
        post=m.t>=infrared.loc[DA].b-.1
        ax.plot(m.t[post],m.compact[post],**component('compact'),lw=1.65,label='Compact dust')
        ax.plot(m.t[:2],m.compact[:2],ls='',marker='.',c=amber,ms=4.2)
        ax.errorbar(e.t,e.flux,e.sigma,color=FC[band],fmt=FM[band],ms=4.2,
                    mfc='white',mew=.95,elinewidth=.86,capsize=1.4,zorder=5)
        ax.set(xlim=(0.,3590.),ylim=(-.11,3.29 if i==0 else 3.64))
        style(ax,'ab'[i],f'SN 2015da   {band}',f'{band} flux density (mJy)',
              xticks=(1000,250),yticks=(.5,.1))
        key(ax,'upper right',handlelength=1.95,labelspacing=.26)
    done(fig,'mixtures','Two explanations for the same SN 2015da infrared photometry')


if __name__=='__main__':
    optical()
    rise()
    dust()
    examples()
