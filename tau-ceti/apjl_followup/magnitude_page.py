"""The separate field-only prediction and the HIP 80816 positive control."""
from plots import plt,tab,heading,decorate,export,TEAL,BLUE,RUST,PALE,GREY,INK,marker,FuncFormatter,emdash
from paths import *
from tables import write,tr,num,gain,ci

def amplitudes():
    d=tab('magnitude_orbits').query("method=='median' and k==21 and run=='supp'")
    b=d[d.primary].sort_values('G')
    fig=plt.figure(figsize=(6.82,2.8))
    a=fig.add_axes([.104,.182,.354,.663])
    h=fig.add_axes([.598,.182,.379,.663])
    a.axvspan(2.81,3.81,color=PALE,zorder=0)
    for row in b.itertuples():
        a.plot([row.G]*2,[row.catalog,row.prediction],lw=.8,color=GREY,alpha=.65)
    a.scatter(b.G,b.catalog,marker='o',s=20,color=BLUE,edgecolor='white',lw=.5,label='Orbit',zorder=3)
    a.scatter(b.G,b.prediction,marker='_',s=34,color=RUST,lw=1.35,label='Field',zorder=4)
    a.set_xlabel('Gaia G magnitude')
    a.set_ylabel('Equivalent AL offset (μas)')
    a.set_xlim(2.29,3.815);a.set_ylim(-885,72)
    a.set_xticks([2.4,2.8,3.2,3.6]);a.set_yticks([-800,-600,-400,-200,0])
    a.legend(loc='lower right',frameon=True,edgecolor='none',framealpha=.98,fontsize=7.6,ncol=2,
             columnspacing=.87,handlelength=1.12,handletextpad=.26)
    heading(a,'Can magnitude predict the offset?','a',1.12)
    h.axhspan(-620,0,color='#FCF0EA')
    h.axhline(0.,color=GREY,lw=.9)
    x=np.geomspace(9.,10200.,251)
    h.plot(x,x,color=GREY,lw=.85,ls='--',zorder=1)
    for z,col,m,txt in [(d[(d.G>=4)&d.central],GREY,'s','Fainter center'),
                        (d[(d.G<3.81)&~d.central],TEAL,'D','Bright shoulders'),
                        (b,RUST,'o','Bright center')]:
        h.scatter(z.raw_gain,z.corrected_gain,s=21,marker=m,c=col,lw=.43,edgecolor='white',label=txt,zorder=4)
    h.set_xscale('log');h.set_xlim(9,10200)
    h.set_yscale('function',functions=(lambda x:np.arcsinh(x/115.),lambda x:115.*np.sinh(x)))
    h.set_ylim(-620,10800)
    h.set_ylabel('After field correction (μas)')
    h.set_xlabel('Raw gain from fixed orbit (μas)')
    h.set_xticks([10,100,1000,10000]);h.set_yticks([-500,-100,0,200,1000,5000])
    for axis in [h.xaxis,h.yaxis]:axis.set_major_formatter(FuncFormatter(emdash))
    h.minorticks_off()
    h.legend(loc='upper left',fontsize=7,handlelength=.94,handletextpad=.26,labelspacing=.17,frameon=True,
             edgecolor='none',framealpha=.92,borderpad=.14)
    heading(h,'Does the fixed orbit still help?','b',1.12)
    for p in [a,h]:decorate(p)
    export(fig,'magnitude','Predicting annual offsets with other stars of similar magnitude')

def control():
    d=tab('beta_her_points').query("method=='median' and model=='field'").sort_values('jd')
    rows=tab('beta_her_fits').query('P==411.04')
    fig=plt.figure(figsize=(6.82,2.75))
    a=fig.add_axes([.085,.19,.443,.645])
    b=fig.add_axes([.702,.19,.27,.645])
    yr=2000.+(d.jd.values-2451545.)/Y
    a.axhline(0.,color=GREY,lw=.7,zorder=1)
    a.vlines(yr,d.al_uas/1000,d.orbit_uas/1000,lw=.85,color=GREY,alpha=.85)
    a.scatter(yr,d.al_uas/1000,s=18,marker='o',color=BLUE,lw=.42,edgecolor='white',label='Visits',zorder=4)
    a.scatter(yr,d.orbit_uas/1000,s=32,marker='_',lw=1.35,color=RUST,label='Fitted',zorder=5)
    a.set_xlim(2014.68,2020.36);a.set_ylim(-12.85,13.95)
    a.set_yticks([-10,-5,0,5,10])
    a.set_xticks(np.arange(2015,2021))
    a.xaxis.set_major_formatter(FuncFormatter(emdash))
    a.set_ylabel('Along scan (mas)');a.set_xlabel('Julian year')
    a.legend(loc='upper left',frameon=True,edgecolor='none',framealpha=.91,fontsize=7.3,ncol=2,
             columnspacing=.64,handlelength=.91,handletextpad=.33,borderpad=.1)
    heading(a,'β Herculis at the spectroscopic timing','a',1.12)
    b.axvspan(13.0,13.10,color=RUST,alpha=.18)
    b.axvline(13.05,color=RUST,lw=.95,ls='--')
    for me,c,m,shift in [('median',BLUE,'o',.1),('weighted',TEAL,'D',-.1)]:
        z=rows[rows.method==me]
        b.errorbar(z.K_kms,np.array([2,1,0])+shift,xerr=z.jk_K_kms,ls='none',lw=1.1,
                   marker=m,ms=4.4,mec='white',mew=.47,color=c,zorder=4)
    b.set_yticks([2,1,0]);b.set_yticklabels(['Raw','Field','Free AL'])
    b.set_ylim(-.5,2.54);b.set_xlim(9.98,14.88);b.set_xticks([10,11,12,13,14])
    b.set_xlabel('Implied K (km s⁻¹)')
    heading(b,'  Effect on K','b',1.12)
    for ax in [a,b]:decorate(ax)
    export(fig,'hercules','External spectroscopic control for the remaining strong astrometric orbit')

def main():
    amplitudes()
    control()
    d=tab('magnitude_summary').query("method=='median' and k==21").set_index('sample')
    rows=[]
    for key,name in [('primary','Bright center'),('external','Outside earlier sets'),('under',r'$G<2.81$'),
        ('range',r'$2.81\le G<3.81$'),('strict','Strict'),('shoulder','Bright shoulders'),('edge',r'$3.81\le G<4$'),
        ('faint',r'$4\le G<6$')]:
        r=d.loc[key]
        rows.append(tr(name,r.n,gain(r.predicted),gain(r.catalog),num(r.med_abs_cat,0),num(r.flat_abs_cat,0),
                       gain(r.before),gain(r.after),int(r.positive_after)))
    write('field_amplitude',rows)
    rows=[]
    for r in tab('beta_her_fits').query('P==411.04').itertuples():
        label=dict(raw='Raw',field='Field',free='Free AL')[r.model]
        offset=ci(r.offset_uas,r.jk_offset_uas,0) if r.model=='free' else num(r.offset_uas,0)
        rows.append(tr(r.method.title(),label,offset,num(r.axis_mas,2),num(r.inc_deg,1),num(r.omega_deg,1),
                       ci(r.K_kms,r.jk_K_kms,2),num(r.cv0_uas/1000,3),num(r.cv_orbit_uas/1000,3)))
    write('hercules',rows)

if __name__=='__main__':main()
