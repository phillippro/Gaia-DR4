"""Dated fit atlas and auxiliary checks from the offline tables."""
from plots import *
from matplotlib.ticker import ScalarFormatter
STARS=['Tau Ceti','Delta Pav','Beta Hyi','Tabit','Rana','HIP 112724','HIP 68895','HIP 83000',
       'Beta Hyi OA','Alpha Cir','HD 33564','HD 113337','HD 128198','HD 82747',
       'Delta Pav OA','Tabit OA','Alpha Cir OA','HD 33564 OA']
def year(jd):return 2017.5+(np.asarray(jd)-EPOCH)/Y
def clean_year(ax,n=6):
    ax.xaxis.set_major_locator(MaxNLocator(nbins=n,steps=[1,1.5,2,2.5,4,5,10]))
    ax.ticklabel_format(axis='x',useOffset=False,style='plain')
    ax.margins(x=.042)
def zero(ax):
    ax.axhline(0,color='#C2CFD8',lw=.85,zorder=1)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,1.5,2,2.5,3,4,5,10]))
    decorate(ax)
def observed(ax,x,y,err,alpha=.8):
    n=len(x)
    ax.errorbar(x,y,yerr=err,ls='none',marker='o',mec='white',mew=.20 if n<180 else .05,
              ms=4.5 if n<50 else 3.7 if n<160 else 2.5 if n<500 else 2.1,color=BLUE,ecolor='#A4BBD0',
              elinewidth=.65 if n<80 else .50 if n<200 else .40,alpha=alpha if n<240 else .57,zorder=2)
def show_pred(ax,x,z,key='common',scale=1.):
    if key=='common':
        ax.scatter(x,z.common/scale,c=TEAL,ec='white',lw=.27 if len(z)<200 else 0,s=12 if len(z)<200 else 3.,marker='D',alpha=.92,zorder=5)
    else:
        ax.scatter(x,z.fixed/scale,facecolors='none',edgecolors=RUST,lw=.74,s=16.2 if len(z)<200 else 4.5,marker='s',alpha=.84,zorder=4)
def extents(*arr):
    q=np.concatenate([np.ravel(v) for v in arr])
    a=min(0,q.min());b=max(0,q.max())
    return a-.085*(b-a),b+.085*(b-a)

def caseplot(name):
    r,j,d=case_data(name)
    fig=plt.figure(figsize=(7.16,5.98))
    v=d[d.block.isin(['V','R'])]
    ph,ref,com,t,y=rv_phase(r,j,v)
    a=fig.add_axes([.109,.668,.364,.227])
    b=fig.add_axes([.608,.668,.362,.227])
    names={'Tau Ceti':'HARPS + Lick','Alpha Cir':'HARPS / DACE','HD 33564':'ELODIE','HD 113337':'SOPHIE',
           'HD 128198':'Gaia RVS','HD 82747':'Gaia RVS'}
    obj=name.removesuffix(' OA')
    inst=names.get(obj,'Lick' if name.startswith('HIP') else 'HARPS')
    for ax in [a,b]:zero(ax)
    a.plot(ph,ref,c=RUST,ls='--',lw=1.32,zorder=4)
    a.plot(ph,com,c=TEAL,lw=1.53,zorder=5)
    observed(a,t,y,v.error.values)
    a.set_ylim(*extents(ref,com,y+v.error.values,y-v.error.values))
    a.set_xlim(-.028,1.028)
    a.set_xticks([0,.25,.5,.75,1]);a.xaxis.set_major_formatter(FuncFormatter(emdash))
    a.set_ylabel('Velocity ('+MPS+')');a.set_xlabel('Phase at %.2f days'%r.P)
    heading(a,'Velocity curve','a',1.052)
    xv=year(v.t)
    observed(b,xv,v.value,v.error.values)
    show_pred(b,xv,v)
    clean_year(b,5);b.set_ylabel('Velocity ('+MPS+')');b.set_xlabel('Julian year')
    b.set_ylim(*extents(v.value+v.error,v.value-v.error,v.common))
    heading(b,inst+'   ·   '+str(len(v))+(' epochs' if 'R' in j.blocks else ' nights'),'b',1.052)
    leg=[marker('o',BLUE,text='Data',size=4),line(RUST,'Published RV','--'),line(TEAL,'Joint RV'),
            marker('s','none',RUST,'Published at scans',4),marker('D',TEAL,TEAL,'Joint at epochs',3.65)]
    fig.legend(handles=leg,ncol=5,bbox_to_anchor=(.538,.994),loc='upper center',handlelength=1.45,columnspacing=1.09)
    for idx,k in enumerate(['G','H']):
        ax=fig.add_axes([.11,.365-.30*idx,.858,.184])
        z=d[d.block==k];x=year(z.t)
        zero(ax)
        observed(ax,x,z.value/1.e3,z.error/1.e3)
        show_pred(ax,x,z,'fixed',1.e3);show_pred(ax,x,z,'common',1.e3)
        ax.set_ylim(*extents((z.value+z.error)/1.e3,(z.value-z.error)/1.e3,z.fixed/1.e3,z.common/1.e3))
        ax.set_ylabel('Along scan (mas)')
        ax.set_xlabel('Julian year',labelpad=2.2)
        clean_year(ax,10)
        txt='Gaia DR4' if not idx else ('Hipparcos 1997' if j.hipversion=='Hip1' else 'Hipparcos 2007')
        add=('   ·   '+('visit correction' if j.model=='visits' else 'uncorrected')) if not idx else ''
        if not idx and obj=='HD 113337':add+=' with acceleration and jerk'
        heading(ax,txt+'   ·   '+str(len(z))+(' visits' if not idx else ' abscissae')+add,'cd'[idx],1.078)
    export(fig,'case%02d'%(STARS.index(name)+1),'Conditional velocity and astrometric fits for '+display(name))

def rvseight():
    data=tab('rvs_checks')
    a=data[(data.G<4)&data.middle].sort_values('G')
    assert len(a)==8
    elem=tab('oa_elements').set_index('source_id')
    values=tab('rvs_rows')
    from kepler import unit_rv
    fig=plt.figure(figsize=(7.2,7.23))
    fig.legend(handles=[marker('o',BLUE,text='Gaia RVS'),line(RUST,'Published, preferred sign','--'),
        line(GREY,'Other sign',':'),line(TEAL,'Fitted signed amplitude')],ncol=4,loc='upper center',bbox_to_anchor=(.52,1.0))
    for i,rec in enumerate(a.itertuples()):
        r=elem.loc[rec.source_id]
        z=values[(values.source_id==rec.source_id)&values.keep]
        n=len(z)
        ax=fig.add_axes([.091+.49*(i%2),.762-.232*(i//2),.387,.151])
        zero(ax)
        dt=z.obs_time_rv.values+2455197.5
        u=unit_rv(dt,r)
        y=z.radial_velocity.values
        err=np.hypot(z.radial_velocity_error.values,rec.jitter/1.e3)
        phase=(dt-EPOCH-r.t0)/r.P%1.
        y=y-np.average(y-u*rec.b/1000.,weights=err**-2)
        ph=np.linspace(0.,1.,440)
        pred=unit_rv(EPOCH+r.t0+r.P*ph,r)/1000.
        nominal=pred*rec.K*(1 if rec.dev_plus<rec.dev_minus else -1)
        ax.plot(ph,-nominal,ls=':',c=GREY,lw=1.)
        ax.plot(ph,nominal,ls='--',c=RUST,lw=1.1)
        ax.plot(ph,pred*rec.b,c=TEAL,lw=1.32)
        observed(ax,phase,y,err,.9)
        ax.set_xlim(-.033,1.033);ax.set_xticks([0,.25,.5,.75,1]);ax.xaxis.set_major_formatter(FuncFormatter(emdash))
        ax.set_ylim(*extents(y-err,y+err,nominal,-nominal,pred*rec.b))
        ax.set_ylabel('RV (km s⁻¹)')
        if i>=6:ax.set_xlabel('Orbital phase')
        heading(ax,rec.label+'   ·   %.1f d'%r.P,chr(97+i),1.075)
        ax.text(.996,1.076,'C = %+.2f'%rec.cos_minus,transform=ax.transAxes,va='bottom',ha='right',color=RUST if rec.cos_minus>0 else TEAL)
    export(fig,'rvseight','Eight bright supplementary near-year solutions with selected epoch velocities')
if __name__=='__main__':
    if '--test' in sys.argv:
        for idx in [0,1,6,9,12]:caseplot(STARS[idx])
    else:
        for name in STARS:caseplot(name)
    rvseight()

