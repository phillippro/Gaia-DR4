"""Uniform two-coordinate comparison for every 210–510 day OrbitalAlternative solution.

S is a cosine in two sky coordinates and is descriptive. C uses actual AL scans.
"""
import sys
import erfa
from scipy.stats import binomtest
from select_sample import BASE, ROOT, RAW, DATA, read, save, np, pd, digest
sys.path.insert(0,str(BASE))
from kepler import Esolve

def band(g):
    cuts=(2.81,3.81,4.,6.,9.,12.,15.,18.)
    return np.array(['<2.81','2.81-3.81','3.81-4','4-6','6-9','9-12','12-15','15-18','18+'])[np.searchsorted(cuts,g,side='right')]

def frame():
    parts=[]
    for run,fn,count in [('main','oa_m',19348),('supp','two_s',221)]:
        r=read(BASE/'raw'/(fn+'.csv'))
        r=r[(r.solution_type=='OrbitalAlternative')&(r.period>=210)&(r.period<510)]
        o=read(RAW/f'directions_{run}.csv')
        assert len(r)==len(o)==count and set(o.source_id)==set(r.source_id)
        z=o.merge(r[['source_id','period','phot_g_mean_mag','bp_rp','semi_major_axis','semi_major_axis_error','ecl_lat']],
                   on='source_id',validate='one_to_one',suffixes=('','_old'))
        assert np.max(abs(z.period-z.period_old))<1.e-8
        print(run, 'missing columns', {k:v for k,v in z.isna().sum().to_dict().items() if v})
        assert z[list(o.columns)].notna().all().all()
        z['run']=run
        parts.append(z)
    d=pd.concat(parts,ignore_index=True).sort_values(['run','source_id']).reset_index(drop=True)
    assert d.source_id.is_unique and len(d)==19569
    d=d.rename(columns={'phot_g_mean_mag':'G'})
    assert not (d.G==3.81).any()
    assert d.G.isna().sum()==1
    d['band']=np.where(d.G.isna(),'missing',band(d.G))
    d['center']=(d.period>=310)&(d.period<410)
    d['significance']=d.semi_major_axis/d.semi_major_axis_error
    return d.drop(columns='period_old')

def sky_scores(a,nt):
    """Vectorized, uniform time weights in an orthonormal tangent basis."""
    y=np.linspace(2014.58,2020.08,nt,endpoint=False)+2.75/nt
    dt=(y-2017.5)*365.25
    hel,bary=erfa.epv00(2451545.+17.5*365.25,dt)
    sun=-hel['p']/np.linalg.norm(hel['p'],axis=1)[:,None]
    pos=-bary['p']
    q=np.linalg.qr(np.column_stack([np.ones(nt),dt]))[0]
    def two(a):
        return a-(a@q)@q.T
    def dot(a,b):
        return np.einsum('ijk,ijk->i',a,b)
    # Each coordinate has its own position and slope, both share one parallax.
    def coefficient(v,p):
        return (dot(v,p)/dot(p,p))[:,None,None]*p
    full=[]
    for u in range(0,len(a),112):
        t=a.iloc[u:u+112]
        ra,dec=np.deg2rad(t[['ra','dec']].to_numpy().T)
        east=np.stack([-np.sin(ra),np.cos(ra),np.zeros(len(ra))],axis=1)
        north=np.stack([-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)],axis=1)
        p=two(np.stack([east@pos.T,north@pos.T],axis=1))
        r=two(np.stack([-north@sun.T,east@sun.T],axis=1))
        r-=coefficient(r,p)
        P,t0,e,A,B,F,H=(t[k].to_numpy()[:,None] for k in ['period','t_periastron','eccentricity',
               'a_thiele_innes','b_thiele_innes','f_thiele_innes','g_thiele_innes'])
        # Use a 2D array of e so the high-eccentricity fallback preserves shape.
        E=Esolve(2.*np.pi*(dt-t0)/P,e)
        x=np.cos(E)-e
        z=np.sqrt(1.-e*e)*np.sin(E)
        v=two(np.stack([B*x+H*z,A*x+F*z],axis=1))
        component=coefficient(v,p)
        loss=dot(component,component)/dot(v,v)
        v-=component
        c=dot(r,v)/np.sqrt(dot(v,v)*dot(r,r))
        full.append(np.column_stack([c,loss]))
    b=np.vstack(full)
    assert np.isfinite(b).all() and np.max(abs(b))<=1.+1.e-12
    return b

def labels(a):
    sels=[(k,d) for k,d in a.groupby('band',sort=False)]
    sels.extend([('G<3.81',a[a.G<3.81]),('G<4',a[a.G<4]),('G>=6',a[a.G>=6])])
    return sels

def counts(k,g):
    x=g[k].dropna().values
    if len(x)==0:return dict(n=0)
    n=len(x)
    pos=int((x>0).sum())
    lo,hi=binomtest(pos,n).proportion_ci(.95,method='exact')
    return dict(n=n,pos=pos,frac=pos/n,lower=lo,upper=hi,median=np.median(x),
                strong=(abs(x)>.5).sum(),strong_pos=(x>.5).sum(),strong_neg=(x<-.5).sum())

def stats(a,key):
    rows=[]
    for run,q in a.groupby('run'):
        for group,t in labels(q):
            for center,m in t.groupby('center'):
                if m.empty:continue
                z=counts(key,m)
                if z['n']>0:rows.append(dict(run=run,band=group,center=center,**z))
    return pd.DataFrame(rows)

def main():
    h,file=(ROOT/'Direction.sha256').read_text().split()
    assert digest(ROOT/file)==h
    a=frame()
    s=sky_scores(a,256)
    fine=sky_scores(a,512)
    a['S']=s[:,0]
    a['uniform_parallax_loss']=s[:,1]
    a['S_512']=fine[:,0]
    print(len(a),'complete catalog comparison, absolute change in S and loss on doubling time grid:',
          np.max(abs(s-fine),axis=0),'changed signs',((s[:,0]>0)!=(fine[:,0]>0)).sum())
    save('sky_directions',a)
    t=stats(a,'S')
    save('sky_summary',t)
    print(t.loc[t.center,['run','band','n','pos','median','strong_pos','strong_neg']].round(3).to_string(index=False))
    b=read(BASE/'out/orientation.tsv')
    m=a.merge(b[['source_id','cos_minus']],on='source_id',validate='one_to_one')
    assert len(m)==147
    for key,v in m.groupby('center'):
        print('Bright central?',key,'C/S sign matches',np.sum(v.S*v.cos_minus>0),'of',len(v),'rho',v.S.corr(v.cos_minus,method='spearman'))

if __name__=='__main__':main()
