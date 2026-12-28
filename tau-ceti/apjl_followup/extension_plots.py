"""Rebuild the additional figures and tables from reduced data alone."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from matplotlib.lines import Line2D
from plots import (R, plt, export, decorate, marker, heading, emdash, FuncFormatter,
                   BLUE, TEAL, RUST, INK, LIGHT, GREY, PALE, GRID)

ROOT=R/'magnitude_extension'
TAB=R/'tables'
def data(k):
    return pd.read_csv(ROOT/'data'/(k+'.tsv'),sep='\t',dtype={'source_id':str,'transit_id':str,'band':str})
def emit(name,rows):
    contents='\n'.join(r if isinstance(r,str) else ' & '.join(map(str,r))+r' \\' for r in rows)
    assert 'nan' not in contents and 'inf' not in contents
    (TAB/('ext_'+name+'.tex')).write_text(contents+'\n')

def sn(v,dp=0):
    if not np.isfinite(v):return r'\ldots'
    if round(float(v),dp)==0:return ('$%.*f$'%(dp,0.))
    return '$%+.*f$'%(dp,v)
def ci(g,dp=0):
    return ('$[%.*f,\\,%.*f]$'%(dp,g.lower,dp,g.upper)) if np.isfinite(g.lower) else r'\ldots'

def pairs():
    p=data('pair_summary').set_index(['method','band','stat'])
    h=data('held_summary').set_index(['method','band','stat'])
    groups=[('under',r'$G<2.81$'),('range',r'$2.81$--$3.81$'),('edge',r'$3.81$--$4$'),('all4to6',r'$4$--$6$')]
    rows=[]
    for category,key,src in [('All pairs','all_pairs',p),(r'$1\,{\to}\,2$ only','both_first_1',p),
         (r'$2\,{\to}\,1$ only','both_first_2',p),('Same row','same_row',p),
         ('Triplets','triplet',p),('Refit sky','sky_resid_pair',p),
         ('Joint fit','contrast',p),('Plus row terms','contrast_rows',p),('Omit AF9 subset','omit_contrast',h)]:
        if key=='contrast':rows.append(r'\midrule')
        row=[category]
        for b,_ in groups[:2]:
            v=src.loc[('median',b,key),:]
            row.extend([int(v.n),sn(v['median']),ci(v),sn(src.loc[('weighted',b,key),'median'])])
        rows.append(row)
    emit('pairs',rows)
    rows=[]
    for b,lab in groups:
        row=[lab]
        for key in ['gain_one','gain_second']:
            v=h.loc[('median',b,key),:]
            row.extend([f'{int(v.positive)}/{int(v.n)}',sn(v['median'],1),ci(v,1),sn(h.loc[('weighted',b,key),'median'],1)])
        rows.append(row)
    emit('holdout',rows)

def transfer():
    a=data('transfer')
    s=data('transfer_summary').set_index(['method','inside','stat'])
    rows=[]
    for method in ('median','weighted'):
        for inside in (True,False):
            f=s.loc[(method,inside),:]
            v=f.loc['gain_abs_star']
            rows.append([method.title(),'In range' if inside else 'Outside',f'{int(v.used)}/{int(v.chosen)}',
                  int(v.pairs),*[sn(f.loc[k,'median']) for k in ('before','expected','after','gain_abs_star')],
                  int(v.positive),ci(v)])
    emit('transfer',rows)
    fig=plt.figure(figsize=(7.06,2.90))
    for j,(inside,box,title) in enumerate([(True,[.104,.196,.372,.615],'Within the color interval'),
                                           (False,[.605,.196,.372,.615],'Outside the color interval')]):
        ax=fig.add_axes(box)
        t=a[(a.method=='median') & a.inside.eq(inside) & (a.n_pairs>=5)].sort_values('G')
        ax.axhline(0.,color=GREY,lw=.78)
        before=t.before/1.e3
        after=t.after/1.e3
        ax.vlines(t.G,before,after,lw=1.0,color=LIGHT,zorder=2)
        ax.scatter(t.G,before,s=13,marker='o',ec=BLUE,fc='white',lw=.65,zorder=3)
        ax.scatter(t.G,after,s=16,marker='D',ec='white',fc=RUST,lw=.35,zorder=4)
        ax.set_xlim(2.8,3.825)
        ax.set_xticks([2.8,3.,3.2,3.4,3.6,3.8])
        ax.set_xlabel('Gaia G magnitude')
        ax.set_ylabel('Field 2 − field 1 (mas)')
        ax.set_ylim((-.7,1.52) if inside else (-1.85,3.18))
        ax.set_yticks([-.5,0,.5,1,1.5] if inside else [-1,0,1,2,3])
        ax.yaxis.set_major_formatter(FuncFormatter(emdash))
        ax.legend(handles=[marker('o','none',BLUE,text='Before',size=4.1),
                marker('D',RUST,text='After correction',size=3.6)],
                loc='lower left',ncol=2,bbox_to_anchor=(-.02,1.006),
                handlelength=1.05,handletextpad=.24,columnspacing=.95,fontsize=7.05)
        decorate(ax)
        heading(ax,title,'ab'[j],1.16)
    export(fig,'field_transfer','Predicted change in the field difference for stars omitted from training')

def colour():
    a=data('colour_summary').set_index(['band','quantity'])
    rows=[]
    for b,lab in [('under',r'$G<2.81$'),('range',r'$2.81$--$3.81$'),('edge',r'$3.81$--$4$'),('all4to6',r'$4$--$6$')]:
        g=a.loc[b]
        t=g.loc['free']
        rows.append([lab,int(t.n),int(t.ccds)-int(t.flagged),int(t.ccds),
                     sn(g.loc['visit','median']),sn(t['median']),ci(t.rename({'lo':'lower','hi':'upper'})),
                     sn(g.loc['ccd','median']),sn(g.loc['with_prior','median'])])
    emit('colour',rows)
    c=data('colour_orbits')
    rows=[]
    for run,b,lab in [('supp','bright',r'Supplementary, $G<3.81$'),('supp','edge',r'Supplementary, $3.81$--$4$'),
            ('supp','4-6',r'Supplementary, $4$--$6$'),('main','4-6',r'Main, $4$--$6$'),('K26','tau',r'K26, $\tau$ Ceti')]:
        t=c[(c.run==run)&(c.band==b)&c.center]
        assert len(t)>0
        rows.append([lab,len(t),int((t.C>0).sum()),sn(t.C.median(),3),int((t.C_color>0).sum()),
            sn(t.C_color.median(),3),'%.3f'%abs(t.change).max()])
    emit('colour_c',rows)


BINS=['6-9','9-12','12-15','15-18','18+']
LABS=['6–9','9–12','12–15','15–18','≥18']
def lab(g):
    if g=='18+':return r'$\ge18$'
    if g=='G>=6':return r'$\ge6$'
    if g=='G<3.81':return r'$<3.81$'
    return g.replace('-','--')
def black(q,dim):
    return str(int(q[dim]))+'/'+str(int(q.n))

def scatter():
    p=data('parallax_full_summary')
    s=data('sky_summary')
    def rowp(run,b,k):
        return p[(p.run==run)&(p.band==b)&(p.selection==k)].squeeze()
    def rows(run,b,k):
        return s[(s.run==run)&(s.band==b)&(s.center==k)].squeeze()
    fig=plt.figure(figsize=(7.06,2.87))
    for j,(box,title) in enumerate([([.083,.203,.389,.607],'Parallax difference'),([.587,.203,.389,.607],'Preferred orientation')]):
        ax=fig.add_axes(box)
        if j:ax.axhline(50.,lw=.75,ls=(0,(4,2)),color=GREY)
        for iscenter,col,mark,off in [(True,RUST,'o',-.105),(False,BLUE,'s',.105)]:
            if j==0:
                t=[rowp('main',b,'central' if iscenter else 'shoulders') for b in BINS]
                y,lo,hi=np.array([[r.med_abs,r.lo,r.hi] for r in t]).T
            else:
                t=[rows('main',b,iscenter) for b in BINS]
                y,lo,hi=np.array([[r.frac,r.lower,r.upper] for r in t]).T*100.
            ax.errorbar(np.arange(len(t))+off,y,yerr=np.vstack([y-lo,hi-y]),ls='none',
                marker=mark,mfc=col if iscenter else 'white',mec=col,mew=.86,ms=4.35,
                elinewidth=1.35,capsize=1.8,capthick=.9,color=col)
        ax.set_xlim(-.45,4.45)
        ax.set_xticks(np.arange(5));ax.set_xticklabels(LABS,fontsize=7.25)
        ax.set_xlabel('Gaia G magnitude')
        ax.set_ylabel('Median |D|' if j==0 else 'Positive S (%)')
        if j:
            ax.set_ylim(32,65.3)
            ax.set_yticks([35,40,45,50,55,60,65])
        else:
            ax.set_ylim(0,5.5)
            ax.set_yticks(np.arange(0,5.4))
        for obj in ax.collections:
            yvals=[xy[1] for seg in obj.get_segments() for xy in seg]
            assert min(yvals)>ax.get_ylim()[0] and max(yvals)<ax.get_ylim()[1]
        ax.legend(handles=[marker('o',RUST,text='310–410 days',size=4.1),
                marker('s','none',BLUE,text='Adjacent intervals',size=3.8)],
                loc='lower left',ncol=2,bbox_to_anchor=(-.022,1.007),
                handlelength=1.05,handletextpad=.23,columnspacing=.85,fontsize=7.03)
        decorate(ax)
        heading(ax,title,'ab'[j],1.17)
    export(fig,'parallax_scatter','Main-run orbital versus single-star parallax differences and signed sky orientations')
    out=[]
    for run,bb in [('main',BINS+['G>=6']),('supp',['G<3.81','3.81-4','4-6','G>=6'])]:
        if run=='supp':out.append(r'\midrule')
        for b in bb:
            a=rowp(run,b,'central');z=rowp(run,b,'shoulders')
            w=rows(run,b,True);u=rows(run,b,False)
            out.append(['Main' if run=='main' else 'Suppl.',lab(b),
                black(w,'pos'),black(u,'pos') if len(u) else r'\ldots','%.2f'%a.med_abs,'%.2f'%z.med_abs if len(z) else r'\ldots',
                '%.0f'%a.physical_uas,'%.0f'%z.physical_uas if len(z) else r'\ldots',sn(a.rho_loss,2),sn(a.rho_S,2)])
    emit('parallax',out)


def repeat():
    a=data('repeat_halves')
    s=data('repeat_summary').set_index(['method','band','stage'])
    t=a[(a.band=='range')&(a.method=='median')]
    assert len(t)==128
    rows=[]
    for method in ('median','weighted'):
        for band,label in [('range','All'),('inside','In range'),('outside','Outside')]:
            u=s.loc[(method,band,'raw'),:]
            v=s.loc[(method,band,'resid'),:]
            r=lambda x:'$[%+.2f,\\,%+.2f]$'%(x.lo,x.hi)
            rows.append([method.title(),label,int(v.n),int(u.same),sn(u.rho,2),r(u),int(v.same),
                      sn(v.rho,2),r(v),int(v.improved),sn(v.gain)])
    emit('repeat',rows)
    fig=plt.figure(figsize=(7.06,3.30))
    scale=lambda x:np.arcsinh(x/.12)
    for j,(stage,title,left) in enumerate([('raw','Before correction',.097),('resid','After correction',.589)]):
        ax=fig.add_axes([left,.177,.392,.657])
        bound=scale(46.)
        ax.set_xlim(-bound,bound);ax.set_ylim(-bound,bound)
        ax.axhline(0.,color=GREY,lw=.68)
        ax.axvline(0.,color=GREY,lw=.68)
        ax.plot([-bound,bound],[-bound,bound],color=GREY,ls=(0,(3,2)),lw=.85,zorder=1)
        k='' if j==0 else '_resid'
        for inside in (False,True):
            g=t[t.inside.eq(inside)]
            x=scale(g['early'+k].values*.001)
            y=scale(g['late'+k].values*.001)
            assert np.max(abs(np.r_[x,y]))<bound-.12
            ax.scatter(x,y,s=15.0 if inside else 13.4,edgecolors='white' if inside else BLUE,
                    facecolors=RUST if inside else 'white',lw=.48 if inside else .69,marker='o' if inside else 's',
                    zorder=4 if inside else 3,alpha=.87)
        ticks=np.array([-10.,-1.,-.2,0.,.2,1.,10.])
        for f in (ax.set_yticks,ax.set_xticks):f(scale(ticks))
        for f in (ax.set_yticklabels,ax.set_xticklabels):f([emdash(x) for x in ticks],fontsize=7.2)
        ax.set_xlabel('Earlier AL offset (mas)');ax.set_ylabel('Later AL offset (mas)')
        ax.legend(handles=[marker('o',RUST,text='In color interval',size=4.15),
            marker('s','none',BLUE,text='Outside',size=3.61)],
            loc='lower left',ncol=2,bbox_to_anchor=(-.023,1.007),
            handlelength=1.0,handletextpad=.3,columnspacing=1.05,fontsize=7.12)
        rho=s.loc[('median','range',stage),'rho']
        ax.text(.033,.94,('ρ = %.2f'%rho).replace('-','−'),ha='left',va='top',transform=ax.transAxes,
            fontsize=8.15,weight='bold',color=TEAL)
        decorate(ax,True)
        heading(ax,title,'ab'[j],1.134)
    export(fig,'offset_repeat','Star-by-star early and late offsets from independent CCD reductions')


def cadence():
    t=data('velocity_bound')
    curves=data('velocity_curve')
    fig=plt.figure(figsize=(7.06,2.92))
    for i,(model,left,title) in enumerate([('one',.087,'One velocity zero point'),('season',.579,'Separate season means')]):
        ax=fig.add_axes([left,.194,.394,.620])
        g=curves[curves.model==model]
        k=t[(t.model==model)&(t['product']=='standard')&(t.period_range=='two_errors')].iloc[0]
        p,lo,hi=g.period.values,g.low.values,g.high.values
        ax.axvspan(k.left,k.right,fc='#E6F2F0',lw=0,zorder=-4)
        ax.axvline(385.2,ls=':',lw=.8,color=TEAL,zorder=-3)
        ax.fill_between(p,lo,hi,fc='#A4C5DE',ec='none',alpha=.48,zorder=1)
        ax.plot(p,hi,color=BLUE,lw=.7)
        ax.plot(p,lo,color=BLUE,lw=1.7)
        ax.plot([310.,410.],[k.observed]*2,color=RUST,lw=1.65)
        ax.text(315.,4.,f'Observed   {k.observed:.2f} m/s',color=RUST,fontsize=7.32)
        ax.text(315.,12.6,'Shaded interval ≥ %.2f m/s'%(np.floor(100*k.lower)/100.),color=BLUE,fontsize=7.32)
        ax.plot(k.at_period,k.grid_min,'o',ms=4.45,mec='white',mew=.55,mfc=BLUE)
        ax.set_xlim(310.,410.);ax.set_ylim(0.,44.)
        ax.set_yticks([0,10,20,30,40])
        ax.set_xticks(np.arange(310.,411.,20.));ax.set_xlabel('Trial period (days)')
        ax.set_ylabel('Velocity rms (m/s)')
        ax.legend(handles=[Line2D([],[],lw=5.,alpha=.65,color='#A4C5DE',label='All phases'),
            Line2D([],[],lw=5.,color='#CDE5DF',label='373.6–396.8 days')],
            loc='lower left',ncol=2,bbox_to_anchor=(-.03,1.009),handlelength=.83,
            handletextpad=.4,columnspacing=1.06,fontsize=7.12)
        decorate(ax)
        heading(ax,title,'ab'[i],1.166)
    export(fig,'velocity_floor','All circular velocity phases at the dates of 113 ESPRESSO19 nights')
    rows=[]
    for model in ['one','season']:
        for band in ['fixed','two_errors','window']:
            q=t[(t.model==model)&(t.period_range==band)]
            a=q[q['product']=='standard'].iloc[0]
            b=q[q['product']=='telluric'].iloc[0]
            label='385.2' if band=='fixed' else ('373.6--396.8' if band=='two_errors' else '310--410')
            # Report rigorous floors rounded down, even at the final displayed digit.
            down=lambda x:'%.3f'%(np.floor(x*1000.)/1000.)
            rows.append([int(a['columns']),label,'%.3f'%a.at_period,down(a.lower),
                     '%.3f'%a.observed,down(a.residual_lower),'%.3f'%b.observed,down(b.residual_lower)])
    emit('cadence',rows)


def alignments():
    a=data('alignments').query("status=='ok'")
    s=data('alignment_summary')
    def row(run,g,p):
        t=s[(s.run==run)&(s.band==g)&(s.period==p)]
        assert len(t)<=1
        return t.iloc[0] if len(t) else None
    rows=[]
    for run,bb in [('supp',['G<3.81','3.81-4','4-6']),('main',['4-6']+BINS),('supp',['9-12','12-15'])]:
        if rows:rows.append(r'\midrule')
        for b in bb:
            q=row(run,b,'central')
            g=row(run,b,'adjacent')
            lim='$[%d,\\,%d]$'%(round(100*q.lower),round(100*q.upper))
            rows.append(['Main' if run=='main' else 'Suppl.',lab(b),black(q,'pos'),lim,sn(q['median'],2),
                int(q.pos_s),int(q.agree),sn(q.rho,2),black(g,'pos') if g is not None else r'\ldots'])
    emit('scans',rows)
    fig=plt.figure(figsize=(7.06,3.18))
    for i,(center,title,left) in enumerate([(True,'Periods of 310–410 days',.086),(False,'Adjacent periods',.575)]):
        q=a[a.center==center]
        ax=fig.add_axes([left,.185,.403,.642])
        ax.axhline(0.,color=GREY,lw=.73);ax.axvline(0.,color=GREY,lw=.73)
        ax.plot([-1,1],[-1,1],ls='--',lw=.8,color=GREY,zorder=1)
        for tag,k,fc,ec,m,sz,z in [
          ('G ≥ 6',q.G>=6,BLUE,'white','o',12,2),
          ('3.81–6',(q.G>=3.81)&(q.G<6),'white',TEAL,'s',15,3),
          ('G < 3.81',q.G<3.81,RUST,'white','D',18,4)]:
            ax.scatter(q[k].S,q[k].C,s=sz,zorder=z,marker=m,fc=fc,ec=ec,lw=.7 if m=='s' else .35,
                       alpha=.56 if m=='o' else .96,label=tag)
        ax.set_ylim(-1.075,1.075);ax.set_xlim(-1.075,1.075)
        ax.set_xticks([-1,-.5,0,.5,1]);ax.set_yticks([-1,-.5,0,.5,1])
        ax.yaxis.set_major_formatter(FuncFormatter(emdash));ax.xaxis.set_major_formatter(FuncFormatter(emdash))
        ax.set_xlabel('Uniform sky cosine, S');ax.set_ylabel('Scan cosine, C')
        ax.legend(loc='lower left',ncol=3,bbox_to_anchor=(-.032,1.008),markerscale=1.06,fontsize=6.95,
                  handlelength=1.05,handletextpad=.18,columnspacing=.7)
        decorate(ax,True)
        heading(ax,title,'ab'[i],1.14)
    export(fig,'sky_scan','Actual scan orientation and a comparison using both tangent coordinates')

def leakage():
    a=data('alignments').query("status=='ok'")
    s=data('alignment_summary')
    rows=[]
    for run,g,label in [('both_bright','G<6',r'Both, $G<6$'),('main','G>=6',r'Main, $G\ge6$'),
                        ('supp','G>=6',r'Suppl., $G\ge6$')]:
        for p in ['central','adjacent']:
            t=s[(s.run==run)&(s.band==g)&(s.period==p)].iloc[0]
            rows.append([label,p.title(),int(t.n),'%.0f'%t.med_diff,'%.0f'%t.med_proj,'%.0f'%t.med_abs_resid,
                int(t.matches),sn(t.rho_difference,2),sn(t.rho_D_loss,2),sn(t.rho_D_C,2)])
    emit('leak',rows)
    fig=plt.figure(figsize=(7.06,3.30))
    sy=lambda x:np.arcsinh(x/.12)
    for i,(mask,title,left) in enumerate([(a.G<6,'Bright orbit sample',.097),(a.G>=6,'Fainter orbit sample',.588)]):
        g=a[mask]
        ax=fig.add_axes([left,.182,.39,.645])
        x=.001*g.parallax_oa_minus_single_pred_uas
        y=g.delta
        limit=sy(max(2.,np.max(abs(np.r_[x,y]))))+.4
        ax.plot([-limit,limit],[-limit,limit],ls='--',lw=.92,color=GREY,zorder=2)
        ax.axhline(0.,lw=.72,color=LIGHT,zorder=0)
        ax.axvline(0.,lw=.72,color=LIGHT,zorder=0)
        for center,m,col,lab in [(True,'o',RUST,'310–410 days'),(False,'s',BLUE,'Adjacent intervals')]:
            t=g.center==center
            ax.scatter(sy(x[t]),sy(y[t]),fc=col if center else 'white',ec='white' if center else col,
                 marker=m,s=13.8 if center else 12.6,lw=.38 if center else .62,alpha=.77,zorder=4 if center else 3,label=lab)
        ticks=np.array([-100.,-10.,-1.,-.2,0,.2,1,10,100])
        ticks=ticks[abs(sy(ticks))<limit-.18]
        if len(ticks)>7:ticks=ticks[abs(ticks)!=.2]
        for f in [ax.set_xticks,ax.set_yticks]:f(sy(ticks))
        for f in [ax.set_xticklabels,ax.set_yticklabels]:f([emdash(v) for v in ticks],fontsize=7.1)
        ax.set_ylim(-limit,limit);ax.set_xlim(-limit,limit)
        ax.set_xlabel('Projected parallax difference (mas)');ax.set_ylabel('Catalog difference (mas)')
        ax.legend(loc='lower left',ncol=2,bbox_to_anchor=(-.026,1.008),fontsize=7.,handlelength=1.05,
                  handletextpad=.25,columnspacing=.9)
        decorate(ax,True)
        heading(ax,title,'ab'[i],1.14)
    export(fig,'parallax_leak','Parallax changes implied by omitting the catalog orbit at the actual scans')


def faintfields():
    t=data('faint_field_summary')
    contrasts=data('faint_pair_summary').query("method=='median' and stat=='all_pairs'").set_index('band')
    faint=data('field_stars').query("status=='ok'").rename(columns={'median_offset':'offset'})
    cov=pd.read_csv(R/'out/field_coverage.tsv',sep='\t',dtype={'source_id':str},low_memory=False)
    f=pd.read_csv(R/'out/field_measurements.tsv',sep='\t',dtype={'source_id':str},low_memory=False)
    bright=cov.merge(f[f.method=='median'],on='source_id',validate='one_to_one')
    rows=[];more=[]
    for b,labstr in zip([6,9,12,15,18],BINS):
        q=t[(t.band==str(b))&(t.method=='median')].iloc[0]
        m=t[(t.band==str(b))&(t.method=='weighted')].iloc[0]
        rows.append([lab(labstr),int(q.selected),int(q.n),int(q.negative),sn(q['median'],1),ci(q,1),
            '$[%.1f,\\,%.1f]$'%(q.q25,q.q75),sn(m['median'],1),sn(q.free,1),'%.1f'%q.med_error])
        pair=contrasts.loc[str(b)]
        more.append([lab(labstr),int(q.before),int(q.after),int(q.left),int(q.entered),
                     int(m.before),int(m.after),int(pair.n),sn(pair['median'],1),ci(pair,1)])
    emit('faint_offsets',rows)
    emit('faint_peaks',more)
    fig=plt.figure(figsize=(7.06,2.74))
    ax=fig.add_axes([.102,.214,.875,.64])
    from scipy.stats import binom
    sy=lambda value:np.arcsinh(np.asarray(value)/.03)
    ax.axvline(6.,ls='--',color=GREY,lw=1)
    ax.axhline(0.,color=GREY,lw=.81)
    for cut in [9,12,15,18]:ax.axvline(cut,color=GRID,lw=.63,zorder=0)
    for i,q in enumerate([bright,faint]):
        col=BLUE if i else TEAL
        ax.scatter(q.G,sy(.001*q.offset),fc=col,ec='white',s=7.4,alpha=.55,lw=.2,zorder=2)
        for b,v in q.groupby('band'):
            a=np.sort(.001*v.offset.values)
            k=max(0,int(binom.ppf(.025,len(a),.5))-1)
            x=v.G.median()
            ax.plot([x,x],sy([a[k],a[-k-1]]),color=RUST,lw=1.8,zorder=3)
            ax.plot(x,sy(np.median(a)),marker='D',ms=4.5,color=RUST,mec='white',mew=.42,zorder=4)
    lim=float(sy(.001*max(abs(bright.offset).max(),abs(faint.offset).max())))+.48
    ticks=np.array([-100.,-10.,-1.,-.1,0.,.1,1.,10.,100.])
    ticks=ticks[abs(sy(ticks))<lim-.1]
    ax.set_ylim(-lim,lim);ax.set_yticks(sy(ticks));ax.set_yticklabels([emdash(v) for v in ticks],fontsize=6.97)
    ax.set_xlim(1.35,max(21.2,faint.G.max()+.24))
    assert bright.G.min()>1.35
    ax.set_xticks([2,4,6,9,12,15,18,21])
    ax.set_xlabel('Gaia G magnitude');ax.set_ylabel('AL intercept (mas)')
    ax.legend(handles=[marker('o',TEAL,text=f'Bright field sample  ({len(bright)})',size=3.5),
        marker('o',BLUE,text=f'Fainter field sample  ({len(faint)})',size=3.5),
        marker('D',RUST,text='Binned medians',size=4)],loc='lower left',ncol=3,fontsize=7.45,
        bbox_to_anchor=(-.02,1.021),handlelength=1.,handletextpad=.25,columnspacing=1.3)
    decorate(ax)
    export(fig,'fainter_field','Fitted along-scan intercepts among field stars over the full magnitude sample')

def main():
    TAB.mkdir(exist_ok=True)
    pairs()
    transfer()
    colour()
    repeat()
    scatter()
    cadence()
    alignments()
    leakage()
    faintfields()
    print('Extension tables and seven plots written.')
if __name__=='__main__':main()
