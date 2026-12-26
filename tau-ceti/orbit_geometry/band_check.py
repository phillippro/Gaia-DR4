"""Sensitivity to the 310 to 410 day period range in the Gaia DR4 paper."""
from envelope import *
from common import loss_mesh
from hipparcos import records,weighted,score
from refit_ccd import st,held,angles
from types import SimpleNamespace
import rv_band
RANGE=np.arange(3100,4101)/10.
MODES=['median_visits','weighted_visits','median_visits_freeAL','weighted_visits_freeAL']

def lock():
    assert st.digest(R/'Band_check.md')==(R/'Band_check.sha256').read_text().split()[0]
    get()

def rv():
    lock()
    r=read('velocities')
    base=read('rv_band')
    rng=np.random.default_rng(rv_band.BASE)
    rows=[]
    for name in base['case'].unique():
        info=rv_band.prepare(r,name,rng)
        d=pd.DataFrame([rv_band.bounds(info,p) for p in RANGE])
        d['case']=name
        tab=base[base['case']==name]
        check(d.set_index('days').loc[tab.days,'K95'],tab.K95)
        print(name,'highest pointwise RV bound',d.K95.max(),flush=True)
        rows.append(d)
    save('band_rv',pd.concat(rows,ignore_index=True))

def residual(s,tag):
    m=int(tag.startswith('weighted'))
    y=s.y[:,m]-s.corr(st.coefs(m,'visits')[0])
    X=s.X if 'freeAL' not in tag else np.c_[s.X,np.ones(len(y))]
    return m,y,X

def gaia():
    lock()
    g,c=get()
    s=st.tau_star()
    out=[];curves=[]
    for tag in MODES:
        r=g[tag+'_held'].values
        m,y,X=residual(s,tag)
        check(held(s,m,y,X),r)
        for a in [590.,350.]:
            dfs=[]
            for i in range(0,len(RANGE),125):
                x=RANGE[i:i+126]
                if len(x)<2:continue
                model=Geometry(g,'freeAL' if tag.endswith('freeAL') else 'base',x)
                cur=evaluate(model,r,a,[5.])[5.]
                dfs.append(cur)
            t=pd.concat(dfs,ignore_index=True)
            b=t.loc[t.upper.idxmin()]
            i,o,u=angles(SimpleNamespace(**dict(b,alpha=a)))
            v=wave(g,b.days)[0]@projected(i,o,u)*a
            check(rms(held(s,m,y-v,X)),b.upper)
            low=t.low.min()
            ref=rms(r)
            out.append(dict(tag=tag,alpha=a,K_limit=5,no_orbit=ref,low=low,high=b.upper,low_change=low-ref,
                 high_change=b.upper-ref,days=b.days,i_deg=i,node_deg=o,u_deg=u,K=b.K_example))
            # Both incident cells contribute at boundaries. Keep the smaller allowance-adjusted bound.
            p=t.groupby('days',as_index=False).agg({'low':'min','fixed_low':'min','upper':'min'})
            check(p.days,RANGE)
            curves.append(p.assign(tag=tag,alpha=a,reference=ref))
            ov=read('bounds').query('tag==@tag and alpha==@a and K_limit==5 and half_width==11.6').iloc[0]
            check(t[t.days.between(373.6,396.8)].upper.min(),ov.upper)
            assert low<=b.upper and b.upper<=ov.upper+1.e-6
            print(tag,a,b.days,low-ref,b.upper-ref,flush=True)
    save('band_gaia',out)
    save('band_curves',pd.concat(curves,ignore_index=True))

def pairs(ceiling=5.):
    lock()
    g,c=get()
    h=records()
    s=st.tau_star()
    hh,he,_=weighted(h,'group')
    labels={k:[k] for k in MODES}
    labels.update(both_external=MODES[:2],both_freeAL=MODES[2:])
    result=[];profiles=[]
    m=1024
    for a in [590.,350.]:
        best={}
        for start in range(310,410,5):
            periods=np.arange(20*start,20*(start+5)+1)/20.
            hg=Geometry(h,'base',periods,custom=hh)
            gs={k:Geometry(g,k,periods) for k in ['base','freeAL']}
            for sign in (-1,1):
                mesh={'hip':loss_mesh(hg,he,sign,a,ceiling,m)}
                for tag in MODES:
                    model='freeAL' if tag.endswith('freeAL') else 'base'
                    mesh[tag]=loss_mesh(gs[model],g[tag+'_held'].values,sign,a,ceiling,m)
                for label,names in labels.items():
                    low=np.maximum.reduce([mesh[k][0] for k in names+['hip']]).min()
                    high=np.maximum.reduce([mesh[k][1] for k in names+['hip']])
                    i,j=np.unravel_index(np.argmin(high),high.shape)
                    value=high[i,j]
                    assert low<=value+1.e-8
                    profiles.append(dict(tag=label,alpha=a,sense=sign,start=start,end=start+5,
                                         low=low,high=value,days=periods[i],phi=2*np.pi*j/m))
                    if label not in best:best[label]=[np.inf,np.inf,None]
                    t=best[label]
                    t[0]=min(low,t[0])
                    if value<t[1]:
                        t[1]=value
                        t[2]=(periods[i],0. if sign==-1 else 180.,(90.-j*360./m)%360.)
            del mesh
        for label,names in labels.items():
            low,high,(p,i,node)=best[label]
            coeff=projected(i,node,0.)*a
            vg=wave(g,p)[0]@coeff
            vh=wave(h,p)[0]@coeff
            changes=[]
            for key in names:
                method,y,X=residual(s,key)
                changes.append((rms(held(s,method,y-vg,X))/rms(held(s,method,y,X)))**2-1.)
            null=score(h,'group',0.)
            hp=score(h,'group',vh)/null-1.
            check(max(changes+[hp]),high)
            status='cannot' if low>0 else 'example' if high<0 else 'unresolved'
            result.append(dict(tag=label,alpha=a,K_limit=ceiling,result=status,low_max_fraction=low,
                     high_max_fraction=high,days=p,i_deg=i,node_deg=node,u_deg=0.,K=0.,
                     gaia_worst_fraction=max(changes),hip_fraction=hp))
            print(a,label,status,round(low,6),round(high,6),p,flush=True)
    ending='' if ceiling==5. else '_'+str(int(ceiling))
    save('band_common'+ending,result)
    save('band_cells'+ending,profiles)

if __name__=='__main__':
    import sys
    for f in (sys.argv[1:] or ['gaia','rv','pairs','higher']):
        {'gaia':gaia,'rv':rv,'pairs':pairs,'higher':lambda:pairs(7.)}[f]()
