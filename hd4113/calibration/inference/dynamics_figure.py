"""Reproduce the censored secular experiments and their denominator choices."""
from illustrate import (np, plt, save, table, PAPER, OUTPUT, NAVY, TEAL, COPPER,
                        BLUE, PALE, GREY, GOLD, PURPLE, MultipleLocator)
import json

D=OUTPUT/'evolution'
DEST=PAPER/'tables'
SAMPLE=['isolated','zero','moderate','approach','recede','front','behind']


def data():
    a=json.loads((D/'extended_B.json').read_text())
    rows=[]
    grid=[]
    for k in SAMPLE:
        r=a['scenarios'][k]
        with np.load(D/('extended_B_'+k+'.npz')) as z:
            i=z['indices'];stop=z['stop'];low=z['emin']<.1
            if k=='isolated':ref=i
            assert np.array_equal(ref,i)
            assert r['n_low']==low.sum() and r['n_close']==(stop==1).sum()
            assert r['n_hierarchy']==(stop==2).sum()
            assert r['n_low_complete']==((stop==0)&low).sum()
            assert len(i)==2400
        active=k!='isolated'
        orbit=r['orbit']
        item=dict(case=k,n=len(i),completed=int((stop==0).sum()),
                   hit_qb=r['n_close'],hit_qC=r['n_hierarchy'],reached_lt_01=r['n_low'],
                   reached_lt_01_completed=r['n_low_complete'],changed_lt_01=r['n_changed'],
                   median_sky_au=orbit['sky'][2] if active else '',
                   depth_au=r['depth_au'] if active else '',vlos_kms=r['speed_kms'] if active else '',
                   median_aB_au=orbit['a_B'][2] if active else '',
                   median_eB=orbit['e_B'][2] if active else '',
                   median_timescale_Myr=orbit['time_C_B'][2]/1.e6 if active else '',
                   min_qB_over_aC=r['min_qB_over_aC'] if active else '',
                   max_dH=r['max_dH'],max_dL=r['max_dL'],max_constraint=r['max_constraint'])
        rows.append(item)
    table(DEST/'wide_trials.csv',rows)
    for mode in ['past','cold']:
        with np.load(D/('extended_'+mode+'.npz')) as z:
            duration=z['duration']
            finished=duration>=1.e7-1.
            e=z['emin'] if mode=='past' else z['emax']
            if mode=='past':index=z['indices']
            else:np.testing.assert_array_equal(index,z['indices'])
        assert len(e)==16800
        for j in range(501):
            cut=j/500.
            hit=(e<cut) if mode=='past' else (e>=cut)
            grid.append(dict(mode=mode,threshold=cut,n=len(e),reached=int(hit.sum()),
                       reached_and_completed=int((hit&finished).sum()),
                       reached_and_stopped=int((hit&~finished).sum()),all_stopped=int((~finished).sum())))
    table(DEST/'excursions.csv',grid)
    return rows,grid


def plot():
    rows,grid=data()
    fig=plt.figure(figsize=(7.1,4.95))
    gs=fig.add_gridspec(2,2,height_ratios=[1.,.92],hspace=.68,wspace=.31)
    for i,(mode,mark,abscissa,title) in enumerate([
            ('past',.1,r'Lower threshold $x$','(a)  Backward from the fitted orbit'),
            ('cold',.9,r'Upper threshold $x$','(b)  Forward from $e_\mathrm{b}=0.01$')]):
        ax=fig.add_subplot(gs[0,i])
        q=[z for z in grid if z['mode']==mode]
        x=np.array([z['threshold'] for z in q])
        y=np.array([z['reached']/z['n'] for z in q])*100
        z=np.array([z['reached_and_completed']/z['n'] for z in q])*100
        ax.fill_between(x,y,z,color='#e8edf0')
        ax.plot(x,y,lw=1.55,c=BLUE,label='Reached threshold')
        ax.plot(x,z,lw=1.35,c=TEAL,ls='--',label='Reached and completed')
        j=np.argmin(abs(x-mark))
        ax.axvline(mark,ls=':',color=GREY,lw=1.)
        ax.scatter([mark]*2,[y[j],z[j]],c=[BLUE,TEAL],s=21,edgecolors='white',lw=.6,zorder=4)
        ax.text(.157 if i==0 else .80,30 if i==0 else 19,f'{y[j]:.1f}%',color=BLUE,fontsize=8,
                ha='left' if not i else 'right')
        ax.text(.157 if i==0 else .80,19 if i==0 else z[j]-7,f'{z[j]:.1f}%',color=TEAL,fontsize=8,
                ha='left' if not i else 'right')
        ax.set(xlim=(0.,1.),ylim=(-1,102),xlabel=abscissa)
        ax.set_title(title,loc='left',pad=6)
        ax.set_ylabel(r'Fraction with $e_\mathrm{b}<x$ (%)' if not i else r'Fraction with $e_\mathrm{b}\geq x$ (%)')
        ax.grid(axis='y',lw=.4,c=PALE)
        ax.set_axisbelow(True)
        ax.xaxis.set_minor_locator(MultipleLocator(.1))
        ax.yaxis.set_minor_locator(MultipleLocator(10))
        if not i:ax.legend(loc='upper left',borderpad=.25,handlelength=2)
    ax=fig.add_subplot(gs[1,:])
    for i,row in enumerate(rows):
        pos=0.
        for key,label,col in [('completed','Completed 10 Myr',TEAL),
                            ('hit_qb',r'$q_\mathrm{b}\leq 0.03$ au',COPPER),
                            ('hit_qC',r'$q_\mathrm{C}\leq8a_\mathrm{b}$',PURPLE)]:
            val=100*row[key]/row['n']
            ax.barh(i,val,left=pos,height=.66,color=col,label=label if i==0 else None)
            pos+=val
        assert abs(pos-100)<1.e-6
        ax.text(102,i,str(row['reached_lt_01'])+' / '+str(row['reached_lt_01_completed']),
                fontsize=7.5,ha='left',va='center',clip_on=False)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(['B omitted']+[f"({q['depth_au']:+.0f}, {q['vlos_kms']:+.2f})".replace('+0,','0,').replace('+0.00','0.00').replace('-','−') for q in rows[1:]])
    ax.set(xlim=(0,100),ylim=(len(rows)-.5,-.53),xlabel='Fraction of matched backward trials (%)')
    ax.set_title('(c)  Sensitivity to the wide stellar companion',loc='left',y=1.14,pad=8)
    ax.text(-.012,1.012,r'$(z_\mathrm{B},\,v_\mathrm{B})$',ha='right',va='bottom',color=NAVY,
            transform=ax.transAxes,fontsize=8)
    ax.text(1.017,1.012,r'$e_\mathrm{b}<0.1$',ha='left',va='bottom',color=NAVY,transform=ax.transAxes,fontsize=8)
    ax.legend(ncol=3,loc='lower center',bbox_to_anchor=(.49,.997),borderaxespad=0.,
              columnspacing=1.8,fontsize=7.4,handlelength=1.25)
    ax.set_axisbelow(True)
    ax.tick_params(axis='y',length=0,pad=5)
    ax.tick_params(top=False)
    ax.xaxis.set_minor_locator(MultipleLocator(10))
    for spine in ['top','left','right']:ax.spines[spine].set_visible(False)
    ax.grid(axis='x',lw=.4,c=PALE)
    save(fig,'excursions')


if __name__=='__main__':plot()
