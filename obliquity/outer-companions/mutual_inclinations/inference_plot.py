"""Correlations with projection and unequal precision taken into account."""
from plots import *
from matplotlib.ticker import PercentFormatter
def inference(gaia='spin_gaia'):
    j=by(R/'spin_joint.csv','variant')
    g=by(R/(gaia+'.csv'),'variant')
    f=plt.figure(figsize=(14.5,7.6),facecolor='white')
    text(f,.04,.925,'What can the orbital inclinations tell us about stellar spin?',20,ink,True)
    text(f,.04,.871,'The minimum tilt is sensitive to measurement precision. The inferred 3D correlation depends on the spin model.',12,sub)
    line(f,.04,.963,.825)
    text(f,.04,.773,'A    What if the two tilts were unrelated?',13.5,ink,True)
    text(f,.04,.727,'20,000 simulations using the nine systems’ angle uncertainties',10.4,sub)
    text(f,.529,.773,'B    Modelled correlation of the two 3D angles',13.5,ink,True)
    text(f,.529,.727,'Population rank correlation of stellar obliquity ψ with plane tilt φ',10.4,sub)
    a=f.add_axes([.080,.250,.383,.408]);axis(a)
    rows=[t for t in read(R/'observed_null_histograms.csv') if t['scale']=='posterior']
    v=col(rows,'rho');w=col(rows,'count')
    # Include every outcome at the observed threshold in the highlighted tail.
    obs=float(by(R/'rank_tests.csv','case')['planets']['rho'])
    shape=np.arange(-13,14)*5./60+obs-1/120
    weights,edges=np.histogram(v,bins=shape,weights=w/w.sum())
    mid=(edges[:-1]+edges[1:])/2
    mask=v>=obs-1.e-7
    assert np.isclose(weights[mid>obs].sum(),sum(w[mask])/w.sum())
    a.grid(axis='y',color=grid,lw=.7);a.set_axisbelow(True)
    a.bar(mid,weights,width=np.diff(edges)*.91,color=np.where(mid>obs,teal,'#9bb4c4'))
    a.set_ylim(0,max(weights)*1.29);a.set_xlim(-1.05,1.055)
    a.set_xticks([-1,-.75,-.5,-.25,0,.25,.50,.75,1.])
    a.set_xticklabels(['−1','−.75','−.5','−.25','0','.25','.5','.75','1'])
    a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    a.set_xlabel('Spearman ρ of |λ| and the median minimum tilt',labelpad=11)
    a.axvline(obs,color=ink,linestyle='--',lw=1.25)
    a.text(obs+.035,max(weights)*1.16,f'Observed  ρ = {obs:.2f}',color=ink,weight='bold')
    a.text(.065,max(weights)*.91,f'{sum(w[mask])/w.sum():.1%} at least this high',color=teal,weight='bold',fontsize=10)
    b=f.add_axes([.713,.250,.191,.408]);axis(b);b.spines['left'].set_visible(False)
    b.set_xlim(-.9,.9);b.set_ylim(7.3,-1);b.set_yticks([])
    b.set_xticks([-.8,-.4,0,.4,.8]);b.set_xticklabels(['−.8','−.4','0','.4','.8'])
    b.set_xlabel('Population Spearman ρ',labelpad=11)
    b.axvline(0,color=orange,linestyle='--',lw=1.3)
    groups=[('Nine planet pairs',j['working'],0),('Use two published ψ',j['replace_two_psi'],1),
        ('Omit HAT-P-11',j['omit_HAT-P-11'],2),('Isotropic spin prior',j['isotropic'],3),
        ('16 motion signals',g['working'],4.7),('Use six published ψ',g['replace_six_psi'],5.7),
        ('Detection adjustment',g['selection_scenario'],6.7)]
    for yy,caption,c in [(-.85,'PUBLISHED ORBITS',teal),(3.98,'GAIA ONLY',navy)]:
        b.text(-.962,yy,caption,transform=b.get_yaxis_transform(),color=c,fontsize=9,weight='bold',va='center')
    for name,r,y in groups:
        vv=[float(r['population_rho'+k]) for k in ['025','16','50','84','975']]
        c=teal if y<=3 else navy
        b.plot([vv[0],vv[4]],[y,y],color=c,lw=1.3)
        b.plot([vv[1],vv[3]],[y,y],color=c,lw=5,solid_capstyle='round')
        b.plot(vv[2],y,'o',ms=6.3,mfc='white',mec=c,mew=1.9)
        b.text(-.962,y,name,transform=b.get_yaxis_transform(),color=ink,va='center',fontsize=10.3)
        b.text(1.05,y,f'{vv[2]:.2f}'.replace('-','−'),transform=b.get_yaxis_transform(),color=c,va='center',weight='bold')
    line(f,.04,.963,.139)
    text(f,.04,.092,'Under a constant dispersion the simulated mean ρ is −0.29.',10,sub)
    text(f,.04,.049,'Unequal errors can mask a positive trend in the measured minimum tilt.',10,sub)
    text(f,.529,.092,'Dots show medians. Thick and thin bars span 68% and 95% of the posterior.',9.8,sub)
    text(f,.529,.049,'All scenarios allow zero. The two samples share three systems.',9.8,sub)
    f.savefig(R/'inference.png',dpi=175);plt.close(f)
if __name__=='__main__':
    inference('intermediate_spin_gaia' if '--draft' in sys.argv else 'spin_gaia')
