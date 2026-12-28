"""Measure signed profile shape at fixed gate without using astrometric centroids."""
from mapping import linked
from scans import *
from levels import central
from pixels import CONDITIONS
from focal import vectorized_null
from scipy.stats import spearmanr
def measure(a):
    valid=(a.gateflags==0)&~a.peak&~a.blend&~a.disagree&(a.af>=2)
    finite=valid&(a.amp>.2)&(a.amp1>.25)&(abs(a.D)<2.25)&(abs(a.x-8.5)<3)&(a.edge<.04)
    bad=a[(~finite)&valid]
    print('Base and restricted window counts',valid.sum(),finite.sum(),'of',len(a))
    groups=[];counts=[];cm=[]
    a=a.assign(tier=np.select([(a.sid==0),a.role=='case'],['tau','other_cases'],default=a.band))
    obs=['D','x','amp','area98','edge','peak_e','bg']
    clip=[col+k for k in CONDITIONS for col in ['shift','shape','change','capped','amp']]
    controls=(a.role=='control')&(~a.sat)&(a['clip']==0)&a.shift33.notna()
    for sel,keep in [('all',np.ones(len(a),bool)),('base',valid),('central',finite),('strict',finite&(a.ci>=100)&(a.ci<1900)&~((a.row==3)&(a.af==9)))]:
        q=a[keep&((a.role!='control')|controls)].copy()
        for name,z in q.groupby('tier'):
            condition=(z.role.iloc[0]=='control')
            keys=obs+clip if condition else obs
            med=z.groupby(['sid','source_id','fov'])[keys].median()
            med=med.join(z.groupby(['sid','source_id','fov']).agg(used=('idx','size'),passes=('idx','nunique')))
            counts.append(dict(selection=sel,tier=name,stars=z.sid.nunique(),n=len(z),visits=z.idx.nunique(),
                      code7=(z['clip']==7).sum(),flagged=z.sat.sum(),odd=(abs(z.D)>=2.25).sum(),weak=(z.amp<=.2).sum()))
            med=med[(med.passes>=3)&(med.used>=5)].reset_index()
            accepted=med.groupby('sid').size()
            med=med[med.sid.isin(accepted[accepted==2].index)]
            if not len(med):continue
            groups.append(med.assign(selection=sel,tier=name))
            for col in keys:
                w=med.pivot(index='sid',columns='fov',values=col)
                for k,y in [('first',w[1]),('second',w[2]),('difference',w[2]-w[1])]:
                    y=y.dropna()
                    if len(y):cm.append(dict(selection=sel,tier=name,measure=col,field=k,positive=(y>0).sum(),**central(y)))
    return pd.concat(groups,ignore_index=True),pd.DataFrame(counts),pd.DataFrame(cm)

def centered_map(a,columns):
    # Medians within star and detector first. Each star has one vote per cell.
    x=a.groupby(['cell','sid'])[columns].median()
    u=x.groupby(level='cell').median()
    u['count']=x.groupby(level='cell').size()
    return u
def against_pixels(t,v,d,a):
    from focal import joined,sample_ccd
    q=sample_ccd(joined(t,v,d))
    q=q[(q.role=='field')&(q.af>1)]
    # Other-star residuals, excluding all 144 image stars.
    e=q[(q.img.fillna('')=='')&(q.G<5)]
    assert set(e.sid).isdisjoint(a.sid)
    p=a[(a.af>=2)&(a.gateflags==0)&(~a.peak)&(~a.blend)&~a.disagree].copy()
    test=p[(p.role=='field')&p.sat].copy()
    u=p[(p.role=='control')&(~p.sat)&(p['clip']==0)&p.shift33.notna()]
    cells=[];compare=[]
    for which,g,lo,hi in [('bright','25',0.,2.81),('tau_band','33',2.81,3.81),('edge','39',3.81,4.),('mid','45',4.,5.)]:
        real=test[(test.G>=lo)&(test.G<hi)]
        res=e[(e.G>=lo)&(e.G<hi)]
        if not len(real) or not len(res):continue
        base=centered_map(u,['D','shape'+g,'change'+g,'shift'+g,'capped'+g,'amp'])
        base.columns=['baseD','capD','change','capshift','capcount','base_amp','controls']
        obs=centered_map(real,['D','area98','amp'])
        obs.columns=['obsD','area','obs_amp','n_real']
        group=centered_map(res,['r','rmed'])
        group.columns=['error','robust','n_residual']
        m=base.join(obs).join(group).dropna().reset_index()
        m['fov']=m.cell//100;m['row']=(m.cell//10)%10
        m['af']=m.cell%10
        m['actual_change']=m.obsD-m.baseD
        m['mismatch']=m.obsD-m.capD
        m['stage']=which
        cells.append(m)
        for name,b in [('both',m),('first',m[m.fov==1]),('second',m[m.fov==2])]:
            block=b.row+10*b.fov
            for k,y in [('baseD','obsD'),('capD','obsD'),('change','actual_change'),('capcount','area'),
                         ('capshift','error'),('capshift','robust'),('baseD','error'),('change','error'),
                         ('actual_change','error'),('mismatch','error'),('obsD','error'),('base_amp','error')]:
                x1=b[k];x2=b[y]
                x=x1-x1.groupby(block).transform('mean');z=x2-x2.groupby(block).transform('mean')
                if x.std()==0 or z.std()==0:continue
                rho=spearmanr(x,z)[0]
                # Randomization is descriptive. Hardware in a row may not be exchangeable.
                pr=np.nan
                if name=='both' and k in ['baseD','capD','change','capshift'] and y in ['obsD','error']:
                    _,pr=vectorized_null(x.to_numpy(),z.to_numpy(),block.values,26380,5000)
                compare.append(dict(stage=which,field=name,proxy=k,measured=y,cells=len(b),
                       min_real=int(b.n_real.min()),min_control=int(b.controls.min()),min_resid=int(b.n_residual.min()),
                       rho=spearmanr(x1,x2)[0],row_rho=rho,permutation=pr,med_distance=np.median(abs(x1-x2)) if k in ['baseD','capD'] and y=='obsD' else np.nan))
    return pd.concat(cells,ignore_index=True),pd.DataFrame(compare)

def sensitivity(p):
    # Use exactly the same numerical G grid for every control. For an artificial
    # cap the shift is in pixels of the first Fourier center, not a DR4 shift.
    g=np.array([2.5,3.3,3.9,4.5,5.5])
    cols=['shift25','shift33','shift39','shift45','shift55']
    items=[]
    for sel,u in p[p.tier=='dim'].groupby('selection'):
        for order in [4,5]:
            w=np.column_stack([np.ones(order),g[:order]-4.,(g[:order]-4.)**2])
            a=[]
            for f in (1,2):
                y=u[u.fov==f].set_index('sid').sort_index()[cols].values[:,:order]
                a.append(np.linalg.lstsq(w,y.T,rcond=None)[0][-1])
            for lab,vals in [('first',a[0]),('second',a[1]),('delta',a[1]-a[0]),('common',.5*(a[0]+a[1]))]:
                items.append(dict(selection=sel,grid=order,field=lab,**central(vals)))
    return pd.DataFrame(items)
def run(partial=False):
    t,v,d=read()
    a=linked(t,v,d,partial)
    s,coverage,values=measure(a)
    print(values.query('selection=="base" and measure=="D" and field!="difference"').pivot(index='tier',columns='field',values='median').round(4))
    print(values.query('selection=="base" and tier=="dim" and measure in ["shift33","shape33","change33"]').round(4).to_string(index=False))
    y=sensitivity(s)
    print(y.query('selection=="base"').round(5).to_string(index=False))
    cells,tests=against_pixels(t,v,d,a)
    print(tests.query('stage=="tau_band" and field=="both"')[['proxy','measured','cells','rho','row_rho','permutation','med_distance']].round(4).to_string(index=False))
    if not partial:
        save('shape_stars',s);save('shape_counts',coverage);save('shape_values',values)
        save('cap_curvature',y)
        save('pixel_cells',cells);save('pixel_tests',tests)
    return s,coverage,values,cells,tests
if __name__=='__main__':run('--partial' in sys.argv)
