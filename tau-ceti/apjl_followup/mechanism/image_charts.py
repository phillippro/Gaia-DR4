"""Show individual Gaia measurements and star-level comparisons separately."""
from charts import *
from pixels import files, vec, fourier
from levels import central
from scipy.stats import rankdata

def windows():
    v=unpack('visits').query('sid==0')
    d=unpack('metrics/case').query('sid==0 and af>1 and gateflags==0').copy()
    a=d.join(v[['row','fov','year','transit_id']],on='idx')
    s=a[a.fov==1].merge(a[a.fov==2],on=['af','row'],suffixes=('1','2'))
    s['hours']=abs(s.year2-s.year1)*365.25*24.
    s['centre']=abs(s.af-5)
    # Same CCD, then nearest in time after preferring the central AF strip.
    s=s.sort_values(['centre','hours','year1'])
    pair=s.iloc[0]
    unit=int(10*pair.row+pair.af)
    print('Example detector',unit,'elapsed hours',pair.hours,flush=True)
    w={row['transit_id']:row for row in files('case',[TAU])}
    fig,axes=plt.subplots(1,2,figsize=(7.15,2.68))
    fig.subplots_adjust(left=.079,right=.887,top=.838,bottom=.204,wspace=.215)
    rows=[]
    for j,ax in enumerate(axes):
        u=a[(a.af==pair.af)&(a.transit_id==pair['transit_id'+str(j+1)])].iloc[0]
        r=w[u.transit_id]
        n=(vec(r,'n_samp_al')*vec(r,'n_samp_ac'))[1:].astype(int)
        edges=np.r_[0,n.cumsum()]
        i=int(u.af)
        x=vec(r,'af19_samples')[edges[i-1]:edges[i]].reshape(18,12)
        np.testing.assert_allclose(x.max(),u.peak_e,atol=.01)
        np.testing.assert_allclose(fourier(x.sum(1)[None,:])[1][0],u.D,atol=1.e-7)
        im=ax.imshow(x.T/1000.,origin='lower',cmap='magma',norm=colors.PowerNorm(.5,vmin=0,vmax=270),aspect='auto',interpolation='nearest')
        title(ax,'ab'[j],['Preceding field','Following field'][j])
        ax.set_xticks([0,3,6,9,12,15,17]);ax.set_yticks([0,3,6,9,11])
        ax.set_xlabel('Along-scan sample')
        if j==0:ax.set_ylabel('Across-scan sample')
        rows.append(dict(source_id=TAU,transit_id=u.transit_id,field=j+1,year=u.year,af=i,row=u.row,code=u['clip'],hours=pair.hours,
                shape=u.D,peak=u.peak_e,area=u.area98))
    cb=fig.colorbar(im,cax=fig.add_axes([.907,.204,.014,.634]),ticks=[0,10,50,125,250])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.2)
    cb.set_label('Thousand electrons',fontsize=7.7,labelpad=1.4)
    save('example_windows',rows)
    write(fig,'windows')

def scatter():
    a=load('replication_cells').query('variant=="main"')
    r=load('replication_tests').query('variant=="main" and field=="both" and mode=="same"').set_index('model')
    f,axes=plt.subplots(1,2,figsize=(7.15,2.63))
    f.subplots_adjust(left=.095,bottom=.19,top=.789,right=.977,wspace=.24)
    xx=['observed','ALspill']
    yy=rankdata(a.value)
    for j,(ax,x) in enumerate(zip(axes,xx)):
        title(ax,'ab'[j],['Measured in 271 stars','Excess shared between neighbors'][j],1.143)
        stage(ax,zero=False,xgrid=True)
        xr=rankdata(a[x])
        for k,(c,m) in enumerate(zip([BLUE,TEAL],['o','s'])):
            sel=a.fov==k+1
            ax.scatter(xr[sel],yy[sel],s=13,marker=m,c=c,lw=.3,ec='white',alpha=.82,
                label=['Preceding','Following'][k])
        v=np.arange(1,111)
        ax.plot(v,np.polyval(np.polyfit(xr,yy,1),v),lw=1.1,c=ORANGE)
        ax.text(1.,1.036,r'$\rho=%.2f$'%r.rho[x],transform=ax.transAxes,ha='right',color=ORANGE,fontsize=8.5)
        ax.legend(ncol=2,fontsize=7.4,handlelength=1,handletextpad=.3,borderaxespad=0,borderpad=0,columnspacing=1.0,
            loc='lower left',bbox_to_anchor=(0.,1.026))
        for func in [ax.set_xticks,ax.set_yticks]:func([1,25,50,75,100])
        ax.set_xlim(-2,113);ax.set_ylim(-2,113)
        ax.set_xlabel(['Measured curvature rank','Simulated curvature rank'][j])
        if j==0:ax.set_ylabel('Rank in 313 other stars')
    write(f,'pattern')

def validate():
    s=load('test_predictions')
    u=s[s.subset!='case'].copy()
    f,axes=plt.subplots(1,2,figsize=(7.15,2.6))
    f.subplots_adjust(left=.099,right=.983,bottom=.214,top=.749,wspace=.217)
    for j,(ax,k) in enumerate(zip(axes,['common','delta'])):
        title(ax,'ab'[j],['Mean of the two fields','Following minus preceding'][j],1.226)
        err=[abs(u[k])]+[abs(u[k]-u[k+'_'+mod]) for mod in ['line','curve']]
        bins=[-np.inf,2.81,3.31,3.81,4.,4.5,5.]
        ticks=['<2.81','3.31','3.81','4.00','4.50','5.00']
        for i in range(len(ticks)):
            sel=(u.G>=bins[i])&(u.G<bins[i+1])
            ax.text(i,1.01,'n=%d'%sel.sum(),transform=ax.get_xaxis_transform(),color=SOFT,ha='center',va='bottom',fontsize=7.1)
            for idx,y in enumerate(err):
                stats=central(y[sel])
                c=[ORANGE,SOFT,TEAL][idx];pos=i+.242*(idx-1)
                if not np.isfinite(stats['lo']):continue
                ax.plot([pos]*2,[stats['lo'],stats['hi']],lw=1.25,color=c)
                ax.plot(pos,stats['median'],marker=['^','o','D'][idx],ms=4.6,color=c,mec='white',mew=.35,
                    label=['No correction','Line','Quadratic'][idx] if i==0 else None)
        ax.set_yscale('log')
        ax.set_yticks([10,30,100,300,1000],['10','30','100','300','1000'])
        ax.minorticks_off()
        stage(ax,False)
        ax.set_xticks(range(6),ticks)
        ax.set_xlabel('Upper limit of successive G intervals')
        if j==0:ax.set_ylabel(r'Median absolute error ($\mu$as)')
        ax.legend(ncol=3,loc='lower left',bbox_to_anchor=(-.012,1.096),fontsize=7.5,borderpad=0,borderaxespad=0,
            handlelength=1,handletextpad=.22,columnspacing=1.25)
    write(f,'predict')

if __name__=='__main__':
    windows()
    scatter()
    if '--early' not in sys.argv:validate()
