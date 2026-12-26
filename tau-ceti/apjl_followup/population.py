"""Audit the full Gaia NSS period census, bright-star selections and contrasts.

All period bins are half-open. Rows, components and unique sources differ.
No orbital fit or velocity cut enters the primary contrast.
"""
from paths import *
from functools import lru_cache
from scipy.stats import hypergeom,fisher_exact
from scipy.optimize import brentq
from scipy.special import logsumexp
from scipy.spatial import cKDTree
OA='OrbitalAlternative'
FAMS={'two_m':'nss_two_body_orbit','two_s':'nss_two_body_orbit_supp',
      'multi_m':'nss_multiple_orbits','multi_s':'nss_multiple_orbits_supp'}
CORE='source_id solution_type period period_error semi_major_axis phot_g_mean_mag bp_rp ecl_lat ecl_lon'.split()

def read_main():
    # The original streaming transaction ended early despite HTTP success.
    # A second query overlaps the first and covers its entire affected ID range.
    # Also allow a complete first response on replay.
    a,b=inp('win_orb'),inp('orb_tail')
    assert not a.source_id.duplicated().any() and not b.source_id.duplicated().any()
    c=inp('orb_ids').sort_values('source_id').reset_index(drop=True)
    x=pd.concat([a,b]).drop_duplicates().sort_values('source_id').reset_index(drop=True)
    assert not x.source_id.duplicated().any() and len(x)==len(c)==453184
    assert x.source_id.equals(c.source_id) and np.array_equal(x.period.values,c.period.values)
    x['solution_type']='Orbital'
    y=inp('win_other')
    z=inp('oa_m')
    w=pd.concat([x[CORE],y[CORE],z.loc[window(z.period),CORE]],ignore_index=True)
    assert window(w.period).all()
    k=w.groupby('solution_type').source_id.agg(['size','nunique'])
    v=inp('window_total').set_index('solution_type').sort_index()
    assert k.index.equals(v.index) and np.array_equal(k.to_numpy(),v.values)
    return w

def nss():
    c=[]
    for key,name in FAMS.items():
        tab=inp('counts_'+name)
        tab['family']=key
        if 'np2' not in tab:tab['np2']=0
        tab['period_values']=tab['np']+tab.np2
        c.append(tab)
    full=save('archive_counts',pd.concat(c,ignore_index=True),16)
    assert full.groupby('family').n.sum().to_dict()==dict(two_m=5901111,two_s=37603,multi_m=16681,multi_s=1153)
    rows=[]
    for key,name in FAMS.items():
        d=read_main() if key=='two_m' else inp(key)
        if key!='two_m':
            cnt=full.loc[full.family==key].set_index('solution_type').sort_index()
            assert d.groupby('solution_type').size().to_dict()==cnt.n.to_dict()
            assert d.period.notna().sum()==cnt['np'].sum()
        if 'period2' in d:
            assert d.period2.notna().sum()==cnt.np2.sum()
            b=d.loc[window(d.period2)].copy()
            for col in ['period','period_error','semi_major_axis']:b[col]=b['period2_error' if col=='period_error' else col+'2']
            rows.append(b[CORE].assign(component=2,family=key))
        rows.append(d.loc[window(d.period),CORE].assign(component=1,family=key))
    a=pd.concat(rows,ignore_index=True)
    a['middle']=central(a.period)
    a['gclass']=groupG(a.phot_g_mean_mag)
    a['cclass']=groupC(a.bp_rp)
    ex=inp('exos')
    a['candidate_source']=a.source_id.isin(ex.source_id)
    # Source and listed solution type; the candidate table does not identify
    # the precise period or component for every row.
    bytype=set((r.source_id,k.strip()) for r in ex.itertuples() for k in str(r.solution_type).split(';'))
    a['candidate_type']=[x in bytype for x in zip(a.source_id,a.solution_type)]
    assert (a.loc[a.candidate_type,'candidate_source']).all()
    assert a.loc[a.phot_g_mean_mag<6,'source_id'].isin(inp('bright6').source_id).all()
    return a

def groupG(g):
    return np.select([g<4,g<6,g<9,g>=9],['G<4','4-6','6-9','9+'],'missing')
def groupC(c):
    return np.select([c<.545,Czone(c),c>1.545],['blue','inside','red'],'missing')
def band_counts(a):
    m=a.middle
    return dict(nperiod=len(a),nsrc=a.source_id.nunique(),ncentral=int(m.sum()),
         nsrc_central=a.source_id[m].nunique(),low=int((a.period<310).sum()),high=int((a.period>=410).sum()),
         central_exosrc=a.source_id[m&a.candidate_source].nunique(),
         central_exotype=a.source_id[m&a.candidate_type].nunique())
def overview(a):
    rows=[]
    for by in [[],['family'],['family','solution_type'],['family','solution_type','component']]:
        for g,d in (a.groupby(by[0] if len(by)==1 else by) if by else [((),a)]):
            tag=dict(zip(by,g if isinstance(g,tuple) else (g,)))
            for label,sel in [('all',d),*d.groupby('gclass')]:
                rows.append(dict(**tag,G=label,**band_counts(sel)))
    b=save('window_census',rows)
    print('Window components / stars / central components / stars',band_counts(a))
    bright=a[a.phot_g_mean_mag<6].copy()
    bright=bright.sort_values(['family','solution_type','period','source_id'])
    save('bright_nss',bright,16)
    save('candidate_window',bright[bright.candidate_source].merge(inp('exos').rename(columns={'solution_type':'catalogue_type'}),on='source_id'),16)
    print('Bright candidates',band_counts(bright))

def match_hip():
    """Associate in 3D unit directions at J2000. Use only unambiguous matches."""
    f=pd.read_csv(RAW/'hipbright.tsv',sep='\t',comment='#',dtype=str).iloc[2:].copy()
    for k in f.columns:f[k]=f[k].str.strip()
    f=f[f.HIP.str.isnumeric().eq(True)].copy()
    for k in ['RAICRS','DEICRS','pmRA','pmDE','Vmag','Plx']:f[k]=pd.to_numeric(f[k],errors='coerce')
    f=f.dropna(subset=['pmRA','pmDE','RAICRS','DEICRS']).reset_index(drop=True)
    b=inp('bright6').dropna(subset=['pmra','pmdec']).copy()
    def coords(ra,dec,px,py,dt):
        x,y=np.radians(ra+dt*px/3.6e6/np.cos(np.radians(dec))),np.radians(dec+dt*py/3.6e6)
        return np.c_[np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)]
    tree=cKDTree(coords(f.RAICRS,f.DEICRS,f.pmRA,f.pmDE,8.75))
    sep,idx=tree.query(coords(b.ra,b.dec,b.pmra,b.pmdec,-17.5),k=2)
    sep=sep*180/np.pi*3600
    t=f.iloc[idx[:,0]].reset_index(drop=True)[['HIP','HD','Vmag','Plx','SpType','MultFlag','CCDM']]
    t['source_id']=b.source_id.values
    t['offset_as'],t['next_as']=sep.T
    t=t[(t.offset_as<1)&(t.next_as>3)].copy()
    t=t[~t.HIP.duplicated(keep=False)]
    return t

def validated():
    rows=[]
    for key,run in [('oa_m','main'),('two_s','supp')]:
        f=inp(key)
        f=f[f.solution_type==OA].copy()
        f['run']=run
        f['solution_origin']='nss_two_body_orbit'+('_supp' if run=='supp' else '')
        assert not f.source_id.duplicated().any()
        rows.append(f)
    a=pd.concat(rows,ignore_index=True)
    cols=['source_id','solution_origin','solution_type']
    vv=inp('val0')
    x=a.merge(vv,how='left',on=cols,validate='one_to_one',indicator=True)
    assert (x._merge=='both').sum()==len(vv)
    x['validrow']=x._merge.eq('both')
    x['different_run']=~x.validrow & x.source_id.isin(vv.source_id)
    x=x.drop(columns='_merge')
    ex=inp('exos')
    r=ex[ex.solution_type.fillna('').str.split(';').apply(lambda t:OA in [u.strip() for u in t])]
    x['catalogue_type']=x.source_id.isin(r.source_id)
    x['catalogue_source']=x.source_id.isin(ex.source_id)
    for u in ['gold_sample','strict_sample']:x[u]=x[u].eq(True)
    x['tier']=x.tier.fillna('none')
    x['gclass']=groupG(x.phot_g_mean_mag)
    x['cclass']=groupC(x.bp_rp)
    x['latclass']=np.select([abs(x.ecl_lat)<30,abs(x.ecl_lat)<60,abs(x.ecl_lat)<=90],['low','mid','high'],'missing')
    x['middle']=central(x.period)
    return x

def conditional(tables):
    """Central conditional two-sided tail and equal-tailed exact 95% CI.

    At fixed margins, # central in the bright group has a noncentral
    hypergeometric distribution in each stratum. Convolve under OR=1,
    then tilt by a common OR for the confidence limits.
    """
    obs=lo=n=0
    f=np.array([1.])
    for a,b,c,d in tables:
        u=max(0,a-d);v=min(a+b,a+c)
        if u==v:continue
        n+=1
        obs+=a
        lo+=u
        z=hypergeom.pmf(np.arange(u,v+1),a+b+c+d,a+c,a+b)
        f=np.convolve(f,z/z.sum())
    if not n:return dict(informative=0)
    k=obs-lo
    support=np.arange(len(f))
    def pm(logodds):
        t=np.log(f)+logodds*support
        return np.exp(t-logsumexp(t))
    def root(fn):return np.exp(brentq(lambda t:fn(pm(t)),-38,38))
    est=0. if k==0 else np.inf if k==len(f)-1 else root(lambda p:p@support-k)
    low=0. if k==0 else root(lambda p:p[k:].sum()-.025)
    high=np.inf if k==len(f)-1 else root(lambda p:p[:k+1].sum()-.025)
    return dict(informative=n,conditional_OR=est,exact_lo=low,exact_hi=high,conditional_p=f[f<=f[k]*(1+1e-10)].sum())
def compare(a,left,right,middle,strata=()):
    x=a.assign(L=left,R=right,M=middle)
    x=x[x.L|x.R].copy()
    assert not (x.L&x.R).any()
    def values(d):return tuple(int(c.sum()) for c in [d.L&d.M,d.L&~d.M,d.R&d.M,d.R&~d.M])
    u,v,w,z=values(x)
    r=dict(a=u,b=v,c=w,d=z,nlo=u+v,nhi=w+z)
    if not (u+v)*(w+z):return r
    odds,p=fisher_exact([[u,v],[w,z]])
    t=[values(d) for _,d in x.groupby(list(strata),dropna=False)] if strata else [values(x)]
    return dict(**r,difference=u/(u+v)-w/(w+z),OR=odds,fisher_p=p,**conditional(t))
def summary_oa(x):
    rows=[];den=[];con=[]
    b=inp('bright6')
    s=out('targets')
    for name,z in x.groupby('run'):
        m=z.phot_g_mean_mag
        a=z[window(z.period)]
        for label,q in [('all',z),('2.81-3.81',z[Gzone(m)]),*z.groupby('gclass')]:
            for c,v in [('all',q),*q.groupby('cclass')]:
                d=v[window(v.period)]
                rows.append(dict(run=name,g=label,colour=c,all_P=len(v),window=len(d),low=int((d.period<310).sum()),
                    centre=int(d.middle.sum()),high=int((d.period>=410).sum()),strict=int(d.strict_sample.sum()),
                    cg=int((d.middle&d.gold_sample).sum()),ct=int((d.middle&d.catalogue_type).sum()),
                    marked=int(d.validrow.sum()),other_run=int(d.different_run.sum())))
        for low,high in [(-2,4),(4,6),(2.81,3.81),(-2,2.81),(3.81,4),(-2,3),(3,3.5),(3.5,4),(4,4.5),(4.5,5),(5,5.5),(5.5,6)]:
            d=b[(b.phot_g_mean_mag>=low)&(b.phot_g_mean_mag<high)]
            o=z[z.source_id.isin(d.source_id)]
            den.append(dict(run=name,gmin=low,gmax=high,catalogue=len(d),with_pm=d.pmra.notna().sum(),
                any_period=len(o),window=window(o.period).sum(),centre=o.middle.sum()))
        n=z[window(z.period)&(m<6)]
        assert set(n.source_id)==set(s[s.run==name].source_id)
        for k,y in [('primary',a),('strict',a[a.strict_sample]),('gold',a[a.gold_sample]),
                    ('no_tier',a[a.tier=='none']),('tier_assigned',a[a.tier!='none']),
                    ('candidate_exact_type',a[a.catalogue_type]),('without_candidates',a[~a.catalogue_source]),
                    ('colour_interval',a[Czone(a.bp_rp)]),('ruwe_lt_1.4',a[a.ruwe<1.4]),
                    ('remove_prior_eight',a[~a.source_id.isin([t[-1] for t in PILOTS.values()]+list(GIANTS.values()))]),
                    ('relative_period_error_lt_5pct',a[a.period_error/a.period<.05]),
                    ('axis_snr_ge_5',a[a.semi_major_axis/a.semi_major_axis_error>=5]),
                    ('year_pm30',a),('equal_log',z[(z.period>=310**2/410)&(z.period<410**2/310)]),
                    ('calibration',a),('overlap_3_4',a),('comparison_4_5',a)]:
            h=y.phot_g_mean_mag
            left=Gzone(h) if k=='calibration' else ((h>=3)&(h<4)) if k=='overlap_3_4' else h<4
            right=(h>=4)&(h<(5 if k=='comparison_4_5' else 6))
            mid=(y.period-Y).abs()<=30 if k=='year_pm30' else y.middle
            for v in [(),('cclass','latclass')] if k in ['primary','remove_prior_eight'] else [()]:
                con.append(dict(run=name,test=k,adjust='+'.join(v) or 'none',**compare(y,left,right,mid,v)))
        for k,sel in [('all_G_sources',b),('has_any_OA',b[b.source_id.isin(z.source_id)])]:
            h=sel.phot_g_mean_mag
            con.append(dict(run=name,test=k,adjust='none',**compare(sel,h<4,(h>=4)&(h<6),sel.source_id.isin(z[z.middle].source_id))))
    save('oa_census',rows)
    save('denominators',den)
    t=save('contrasts',con)
    print(t[(t.run=='supp')&t.test.isin(['primary','remove_prior_eight','strict','gold','all_G_sources','has_any_OA'])].round(5).to_string(index=False))
    bright=x[(x.phot_g_mean_mag<6)&window(x.period)].merge(match_hip(),on='source_id',how='left',validate='one_to_one')
    save('bright_alternatives',bright.sort_values(['run','source_id']),16)
    print('Bright OA',len(bright),'Hipparcos associations',bright.HIP.count())
    print(bright.loc[bright.catalogue_source,['source_id','period','catalogue_type','HIP','HD','SpType']].round(3).to_string(index=False))
def main():
    assert int(inp('counts_bright').n.iloc[0])==len(inp('bright6'))==6595
    a=nss()
    overview(a)
    x=validated()
    summary_oa(x)
    for name in ('val1','val2'):
        f=inp(name)
        print(name,len(f),f.solution_type.value_counts().to_dict())
if __name__=='__main__':main()
