"""Supplemental figures. All panels use saved numerical values."""
from atlas import *
def tau():
    f=plt.figure(figsize=(7.24,5.10))
    p=tab('tau_profile').query("method=='median' and variant=='base' and model=='visits'").sort_values('P')
    x=p.P
    a=f.add_axes([.093,.642,.87,.256])
    for k,c,txt,ls in [('gain',INK,'Joint fit','-'),('V_part',TEAL,'Velocities','--'),('G_part',RUST,'Gaia','-'),('H_part',GOLD,'Hipparcos',':')]:
        a.plot(x.values,p[k].values,c=c,ls=ls,lw=1.46 if k=='gain' else 1.06,label=txt)
    a.set_ylim(min(-2.5,p.G_part.min()-.5,p.H_part.min()-.5),24.5)
    a.set_ylabel('Gain in χ²');a.set_xlim(310,410)
    a.axvline(385.2,c=PURPLE,lw=.75,ls=':')
    a.text(386.3,19.5,'385.2 d',color=PURPLE,fontsize=7.6)
    a.scatter([363.577],[21.314],s=18,c=INK,edgecolors='white',lw=.5,zorder=4)
    a.text(358.,20.6,'363.58 d',ha='right',fontsize=7.6)
    a.legend(loc='lower right',ncol=4,bbox_to_anchor=(1.015,1.016),fontsize=7.15,columnspacing=1.)
    a.xaxis.set_major_locator(MultipleLocator(10))
    decorate(a);heading(a,'Common circular fit','a',1.065)
    b=f.add_axes([.093,.358,.87,.203])
    for k,c,txt,ls in [('Lick',RUST,'Lick','-'),('HARPS',BLUE,'HARPS','-'),('DACE_shared',TEAL,'DACE (shared HARPS)','--')]:
        q=tab('rv_scan')
        z=q[(q.series==k)&(q.model=='offset')]
        b.plot(z.period.values,z.power.values*100.,c=c,ls=ls,lw=1.32,label=txt)
    b.set_xlim(310.,410.);b.set_ylabel('Power (%)');b.set_xlabel('Period (days)',labelpad=2.25)
    b.set_ylim(0,max(10.,1.085*b.get_ylim()[1]))
    b.xaxis.set_major_locator(MultipleLocator(10))
    b.yaxis.set_major_locator(MaxNLocator(nbins=4))
    b.legend(loc='lower right',bbox_to_anchor=(1.012,1.),ncol=3,fontsize=7.13,columnspacing=1.)
    decorate(b);heading(b,'Separate velocity searches','b',1.062)
    a.set_xticklabels([])
    for i,name in enumerate(['K26','physical']):
        ax=f.add_axes([.093+.484*i,.079,.385,.176])
        d=tab('espresso_points')
        y=d[(d.source==name)&(d.era=='ESPRESSO19')&(d['product']=='standard')].sort_values('t')
        assert len(y)==113
        t=year(y.t)
        ax.axhline(0,c=LIGHT,lw=.8)
        ax.scatter(t,y.v,c=BLUE,ec='white',s=12,lw=.3,zorder=3)
        ax.scatter(t,y.nominal,facecolors='none',ec=RUST if i==0 else TEAL,s=12.8 if i==0 else 9.,lw=.65 if i==0 else .62,marker='s' if not i else 'D',zorder=4)
        ax.set_xlim(2019.4,2023.88)
        ax.set_ylim(*extents(y.v,y.nominal))
        ax.set_xticks(np.arange(2020,2024));ax.ticklabel_format(axis='x',useOffset=False,style='plain')
        ax.set_xlabel('Julian year',labelpad=1.6);ax.set_ylabel('RV ('+MPS+')',labelpad=2)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        decorate(ax)
        heading(ax,'ESPRESSO and '+['K26','the 363.58 d fit'][i],'cd'[i],1.09)
    export(f,'tautests','τ Ceti near-year profiles and out-of-sample ESPRESSO predictions')
def controls():
    from physical import dynamical
    fig=plt.figure(figsize=(7.14,3.80))
    a=fig.add_axes([.092,.187,.378,.653])
    b=fig.add_axes([.604,.187,.374,.653])
    p=tab('rv_orbits').query("label=='HD 33564' and blocks=='VR'").iloc[0]
    z=tab('rv_orbit_points').query("label=='HD 33564' and blocks=='VR'")
    print('spectroscopic residual',np.max(abs(z.value-z.model-z.dev)))
    ph=np.linspace(0.,1.,385)
    from kepler import velmat
    def clean_curve(ax,p):
        s=velmat(EPOCH+ph*p.P,p.P,p.e,0.)
        w=np.deg2rad(p.omega)
        ax.plot(ph,s@np.array([np.cos(w),np.sin(w)])*p.K,c=TEAL,lw=1.5,zorder=4)
        ax.set_xlim(-.03,1.03)
        ax.set_xticks([0,.25,.5,.75,1.]);ax.xaxis.set_major_formatter(FuncFormatter(emdash))
        ax.set_xlabel('Phase at %.2f days'%p.P)
        ax.set_ylabel('Velocity ('+MPS+')')
        zero(ax)
    clean_curve(a,p)
    for k,mark,c,lab in [('V','o',BLUE,'ELODIE'),('R','s',RUST,'RVS')]:
        q=z[z.block==k]
        phase=((q.t.values-EPOCH-p.t0)/p.P)%1
        a.errorbar(phase,q.value,yerr=q.error,marker=mark,ms=3.65,c=c,mec='white',mew=.23,ecolor=c,
            elinewidth=.57,alpha=.78,ls='',label=lab+" (n = %d)"%len(q))
    a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2,handlelength=.8)
    heading(a,'HD 33564','a',1.13)
    p=tab('sophie_joint').query("blocks=='GHV'").iloc[0]
    z=tab('sophie_points').query("block=='V' and blocks=='GHV'")
    clean_curve(b,p)
    from kepler import unit_rv
    phase=((z.t.values-EPOCH-p.t0)/p.P)%1
    y=z.value-z.rephased+unit_rv(z.t.values,p)*p.K
    observed(b,phase,y,z.error)
    b.text(.5,1.04,'SOPHIE after fitted drift (n = %d)'%len(z),color=BLUE,transform=b.transAxes,ha='center',fontsize=7.7)
    heading(b,'HD 113337','b',1.13)
    export(fig,'hosts','Flexible orbital fits for two known hosts')
if __name__=='__main__':
    tau()
    controls()

