"""Independent arithmetic checks from reduced tables. No network or raw input."""
from pathlib import Path
import sys,hashlib,json,csv
import numpy as np
import pandas as pd
import erfa
from scipy.stats import spearmanr
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/'out'
DATA=HERE/'data'
SKY=['east','north','mu_e','mu_n','pf']
def load(k,base=DATA):
    return pd.read_csv(base/(k+'.tsv'),sep='\t',dtype={'source_id':str,'transit_id':str},low_memory=False)
def equal(a,b,tol=1.e-7):
    np.testing.assert_allclose(a,b,rtol=1.e-10,atol=tol)
def plans():
    for k in ['Plan','Pairs','Direction','Colour','Diagnostics','Repeat','Coverage','Contrast']:
        h,n=(HERE/(k+'.sha256')).read_text().split()
        assert n==k+'.md' and hashlib.sha256((HERE/n).read_bytes()).hexdigest()==h
    a=load('orientation',OUT)
    b=a[(a.run=='supp')&(a.G<3.81)&a.middle]
    assert len(b)==28 and b.cos_minus.gt(0).all() and (b.eligible).sum()==17
    def cuts(x):
        counts=[len(x)]
        for k in ('early_comparison','pilot','candidate'):
            x=x[~x[k]]
            counts.append(len(x))
        assert x.external.all()
        return counts
    assert cuts(b)==[28,18,15,14] and cuts(b[b.eligible])==[17,9,7,6]
    assert len(a)==147
    fs=load('field_coverage',OUT)
    assert len(fs)==535 and fs.status.eq('ok').sum()==471
    assert set(fs.source_id).isdisjoint(load('epoch_statistics',OUT).source_id)
    print('Selection history, original field cohort, overlapping exclusions and eight local plans checked.')

def velocity():
    nights=load('espresso_nights',OUT)
    tab=load('velocity_bound')
    assert len(tab)==12
    for r in tab.itertuples():
        q=nights[(nights['sample']=='guard') & (nights['product']==r.product)&(nights.era=='ESPRESSO19')]
        assert len(q)==r.n==113
        assert int(r.columns) in (1,5)
        B=np.ones((len(q),1)) if r.columns==1 else np.eye(5)[pd.factorize(q.season)[0]]
        M=np.eye(len(q))-B@np.linalg.pinv(B)
        norm=lambda x:np.linalg.norm(x)/np.sqrt(len(q))
        equal(norm(M@q.rv.values),r.observed)
        equal(r.k_times_period,2*np.pi*149597870700/86400*.59/273.88385140842115*np.sin(np.deg2rad(48.)))
        equal(r.guard,r.step*r.k_times_period/(2*r.left)*(1/r.left+2*np.pi*norm(q.t-q.t.mean())/r.left**2))
        equal(r.lower,r.grid_min-r.guard)
        equal(r.residual_lower,r.lower-r.observed)
        # Re-evaluate a shifted grid with independent sine/cosine basis and SVD.
        # A changed time origin rotates both columns, preserving singular values.
        t=q.t.to_numpy()-q.t.min()
        for p in np.r_[np.linspace(r.left,r.right,151),r.at_period]:
            phi=t*2*np.pi/p
            z=M@np.stack([np.sin(phi),np.cos(phi)],axis=-1)
            floor=np.linalg.svd(z,compute_uv=False)[-1]*r.k_times_period/(p*np.sqrt(len(q)))
            assert floor>r.lower-1.e-7
            if p==r.at_period:equal(floor,r.grid_min)
    x=tab[(tab['product']=='standard')&(tab.period_range=='two_errors')].set_index('model')
    equal(x.loc['one','observed'],.89965,.00001)
    equal(x.loc['one','lower'],18.85817,.00001)
    equal(x.loc['season','lower'],18.20935,.00001)
    print('All-phase velocity floors verified at both products, both baselines and three period ranges.')

def bright():
    f=load('field_visits',OUT)
    a=load('pairs')
    s=load('transfer')
    assert len(a)==942 and len(s)==278
    total=np.zeros(3,dtype=int)
    rotations=[]
    for sid,v in f.groupby('source_id'):
        # Work on the rounded detector time difference only for the spacing
        # check. The pair selection always uses unrounded times.
        v=v.sort_values('year_offset',kind='stable')
        t=v.year_offset.to_numpy()
        fo=v.fov.to_numpy()
        I=~v.year_offset.duplicated(keep=False).values
        dt=np.diff(t)*24.*365.25
        h=np.angle(v.north.to_numpy()+1j*v.east.to_numpy())
        deg=abs(np.angle(np.exp(1j*np.diff(h))))*180./np.pi
        seed=(dt>0)&(dt<5)&I[1:]&I[:-1]&(fo[1:]!=fo[:-1])
        assert np.all(deg[seed]<1.)
        rotations.extend(deg[seed])
        total+=np.array([(seed & (fo[:-1]==k)).sum() for k in (1,2)]+[(seed[:-1]&seed[1:]).sum()])
        row=a[(a.source_id==sid)&(a.method=='median')].iloc[0]
        assert int(seed.sum())==row.all_pairs_n
        y=v['median'].values
        z=np.where(fo[:-1]==1,y[1:]-y[:-1],y[:-1]-y[1:])
        if seed.sum()>=5:equal(np.median(z[seed]),row.all_pairs)
        else:assert np.isnan(row.all_pairs)
        if row.band=='range' and seed.sum()>=5:
            c=v.median_visits.values
            after=np.median((z-np.diff(c)*np.diff(fo))[seed])
            record=s[(s.source_id==sid)&(s.method=='median')].iloc[0]
            equal(after,record.after)
            equal(abs(row.all_pairs)-abs(after),record.gain_abs_star)
    assert list(total)==[8884,4459,4419]
    assert .75<max(rotations)<.77
    q=a[a.method=='median']
    assert q.all_pairs.notna().sum()==443
    for b,n,m in [('under',43,-334.347),('range',133,262.915)]:
        u=q[q.band==b].all_pairs.dropna()
        assert len(u)==n
        equal(u.median(),m,.01)
    t=s[(s.method=='median')&s.inside]
    assert len(t)==58 and t.n_pairs.sum()==1857 and (t.gain_abs_star>0).sum()==49
    equal([t.before.median(),t.after.median()],[265.36,79.91],.01)
    c=load('colour_field')
    e=c[c.G<4]
    assert e.nccd.sum()==167690 and (e.nccd-e.nsat).sum()==18
    assert c.saturation.notna().sum()==44 and c[c.saturation.notna()].G.min()>=5.
    x=load('colour_orbits').query("band=='bright' and center")
    assert len(x)==28 and (x.C_color>0).all()
    m=load('repeat_halves').query("method=='median' and band=='range'")
    assert len(m)==128 and (m.gain>0).sum()==42
    equal(m.gain,abs(m.late_resid)-abs(m.late_resid-m.early_resid))
    equal([spearmanr(m.early,m.late)[0],spearmanr(m.early_resid,m.late_resid)[0]],[.238,-.034],.0006)
    held=load('held').query("method=='median' and band=='range'")
    assert (held.gain_second>0).sum()==69
    equal(held.gain_second,held.six-held.seven)
    print('13,343 pairs, 4,419 triplets, visit transfer, half-mission, color and field-model checks passed.')


def xy(d,dt):
    # Bisection checks the Newton solve. Reference epoch is J2017.5.
    z=2*np.pi*np.remainder((dt-d.t_periastron)/d.period,1.)
    lo=np.zeros_like(z);hi=np.zeros_like(z)+2*np.pi
    for _ in range(55):
        m=(lo+hi)/2.
        flag=m-d.eccentricity*np.sin(m)<z
        lo[flag]=m[flag];hi[~flag]=m[~flag]
    e=(lo+hi)*.5
    a=np.cos(e)-d.eccentricity
    b=np.sqrt(1.-d.eccentricity**2)*np.sin(e)
    return np.column_stack([d.b_thiele_innes*a+d.g_thiele_innes*b,
                            d.a_thiele_innes*a+d.f_thiele_innes*b])

def resid(X,y):
    return y-X@np.linalg.lstsq(X,y,rcond=None)[0]
def unit(x,y):
    return float(np.dot(x,y)/np.linalg.norm(x)/np.linalg.norm(y))

def sky():
    s=load('sky_directions')
    a=load('parallax_full')
    assert len(s)==19569 and s.source_id.is_unique and (s.run=='main').sum()==19348
    assert s.G.isna().sum()==1 and set(a.source_id)==set(s.source_id) and len(a)==len(s)
    assert ((s.S>0)!=(s.S_512>0)).sum()==5
    assert (((s.S>0)!=(s.S_512>0))&s.center).sum()==1
    assert (a.astrometric_params==95).all()
    equal(a.D,(a.parallax_oa-a.parallax_single)/np.sqrt(a.parallax_error_oa**2+a.parallax_error_single**2))
    x=a[(a.run=='main')&(a.G>=6)]
    assert len(x)==19325
    assert ((x.G>=9)&(x.G<12)&x.center&(x.S>0)).sum()==823
    assert ((x.G>=12)&(x.G<15)&x.center&(x.S>0)).sum()==1203
    assert ((x.G>=15)&(x.G<18)&x.center&(x.S>0)).sum()==864
    equal([x[x.center].abs_D.median(),x[~x.center].abs_D.median()],[2.7505715,1.514],.00051)
    assert len(x[x.center])==6172
    y=a[(a.run=='supp')&(a.G>=6)]
    assert len(y)==96 and y.G.min()>=10.
    equal([y[y.center].abs_D.median(),y[~y.center].abs_D.median()],[1.07556,1.978],.00055)
    expected=set(y.source_id)
    for floor in [6,9,12,15,18]:
        g=x[(x.G>=floor)&((floor==18)|(x.G<floor+3))]
        for inside,n in [(True,64),(False,32)]:
            v=g[g.center==inside]
            hh=lambda sid:hashlib.sha256(('orbit28:'+sid).encode()).digest()
            expected.update(sorted(v.source_id,key=hh)[:n])
    assert expected==set(load('sample').source_id) and len(expected)==576
    ids=set(s[s.G<6].source_id)|expected
    assert len(ids)==723 and ids==set(load('parallax_sample').source_id)
    # Direct spherical cross product and joint 512-row design, with no
    # separate removal of the constant/linear terms from each coordinate.
    dt=(2014.58+(np.arange(256)+.5)*(5.5/256)-2017.5)*365.25
    h,b=erfa.epv00(2451545.,17.5*365.25+dt)
    sun=-h['p']/np.linalg.norm(h['p'],axis=1,keepdims=True)
    base=np.tile(np.eye(2),(256,1))
    common=np.c_[base,base*np.repeat(dt/365.25,2)[:,None]]
    err=[]
    for d in s[s.source_id.isin(ids)].itertuples():
        phi,dec=np.deg2rad([d.ra,d.dec])
        u=np.array([np.cos(phi)*np.cos(dec),np.sin(phi)*np.cos(dec),np.sin(dec)])
        l=np.array([-np.sin(phi),np.cos(phi),0])
        vec=np.column_stack([l,np.cross(u,l)])
        r=(np.cross(u,sun)@vec).ravel()
        H=np.c_[common,(-b['p']@vec).ravel()]
        v=xy(d,dt).ravel()
        w=resid(H,v)
        loss=1.-np.linalg.norm(w)**2/np.linalg.norm(resid(common,v))**2
        err.append([unit(w,resid(H,r))-d.S,loss-d.uniform_parallax_loss])
    equal(err,np.zeros_like(err),1.e-9)
    print('19,569 OA joins, all 576 ranked sources and 723 independent sky projections, max errors',np.abs(err).max(0))


def field_grid(h,y,t):
    # Solve the whole model at each trial instead of residualizing the
    # orbital columns against the sky columns once.
    grid=np.sort(np.unique(np.r_[1./np.linspace(.001,.01,181),160.,365.25,385.2,642.]))
    null=np.sum(resid(h,y)**2,axis=0)
    score=[]
    for P in grid:
        theta=t*2.*np.pi*365.25/P
        B=np.column_stack([h[:,0]*np.cos(theta),h[:,0]*np.sin(theta),
                           h[:,1]*np.cos(theta),h[:,1]*np.sin(theta)])
        score.append(1.-np.sum(resid(np.c_[h,B],y)**2,axis=0)/null)
    return grid[np.argmax(score,axis=0)],np.max(score,axis=0)

def visits():
    obs=load('orbit_visits')
    entries=load('orbit_stars').set_index('source_id')
    checks=load('parallax_sample').set_index('source_id')
    meta=load('sky_directions').set_index('source_id')
    assert len(entries)==576 and entries.index.is_unique
    assert set(obs.source_id)==set(entries[entries.status=='ok'].index)
    assert not obs.duplicated(['source_id','transit_id']).any()
    err=[]
    for sid,t in obs.groupby('source_id'):
        r=entries.loc[sid]
        assert len(t)==r.visits and t.ccd.sum()==r.accepted and (t.ccd>=5).all()
        d=meta.loc[sid]
        h=t[SKY].to_numpy()
        v=np.sum(xy(d,t.year_offset.to_numpy()*365.25)*h[:,:2],axis=1)*1.e3
        v0=resid(h[:,:4],v)
        v1=resid(h,v)
        u=resid(h,-np.ones(len(h)))
        z=unit(v1,u)
        err.append(abs(z-r.C))
        extra=resid(np.c_[h,np.ones(len(h))],v)
        equal(1.-extra@extra/(v1@v1),z*z,2.e-8)
        equal(1.-v1@v1/(v0@v0),r.loss)
        equal(-np.linalg.lstsq(h,v,rcond=None)[0][-1],r.parallax_oa_minus_single_pred_uas,3.e-5)
        if np.isfinite(r.C_color):
            H=np.c_[h,t.colour_factor]
            equal(unit(resid(H,v),resid(H,-np.ones(len(H)))),r.C_color)
        assert r.catalog_good==checks.loc[sid,'astrometric_n_good_obs_al_single']
    assert max(err)<1.e-8 and abs(entries.C-entries.C_alt).max()<1.e-5
    print('Orbit census',len(entries),'sources,',len(obs),'usable scans. Maximum independent C difference',max(err))

    table=load('field_roster')
    assert len(table)==480 and table.use.sum()==475
    assert set(table[~table.use].source_id).isdisjoint(entries.index)
    assert (table.groupby('band').size()==96).all()
    assert table.groupby('band').use.sum().tolist()==[92,96,95,96,96]
    field=load('field_stars').set_index('source_id')
    v=load('field_visits')
    assert set(field.index)==set(table[table.use].source_id) and len(field)==475
    assert set(v.source_id)==set(field[field.status=='ok'].index)
    assert not v.duplicated(['source_id','transit_id']).any()
    pairs=load('faint_pairs').set_index(['source_id','method'])
    assert pairs.index.is_unique and len(pairs)==2*v.source_id.nunique()
    first=set(field[field.status=='ok'].groupby('band').head(3).index)
    for sid,t in v.groupby('source_id'):
        x=t[SKY].to_numpy()
        r=field.loc[sid]
        assert r.visits==len(x)>=20 and r.groups==t.group.nunique()>=10 and (t.ccd>=5).all()
        assert t.ccd.sum()==r.accepted
        h=np.c_[x,np.ones(len(x))]
        y=t[['median','weighted']].to_numpy()
        equal(np.linalg.lstsq(h,y,rcond=None)[0][-1],[r.median_offset,r.weighted_offset],1.e-5)
        # Rebuild close pairs in field order from individual visits. The primary
        # implementation uses unwrapped scan angles and signed first differences.
        dates=t.year_offset.values
        unique=~t.year_offset.duplicated(keep=False).values
        f=t.fov.to_numpy(int)
        sep=np.sum(x[:-1,:2]*x[1:,:2],axis=1)
        idx=np.flatnonzero((np.diff(dates)>0)&(np.diff(dates)*365.25*24<5)&
                           (f[:-1]!=f[1:])&unique[:-1]&unique[1:]&(sep>np.cos(np.deg2rad(1.))))
        j2=idx+(f[idx]==1).astype(int)
        j1=idx+(f[idx]==2).astype(int)
        assert np.all(f[j2]==2) and np.all(f[j1]==1)
        for col,method in enumerate(['median','weighted']):
            record=pairs.loc[(sid,method)]
            assert len(idx)==record.all_pairs_n
            if len(idx)>=5:equal(np.median(y[j2,col]-y[j1,col]),record.all_pairs,1.e-5)
            else:assert np.isnan(record.all_pairs)
        if sid in first:
            for design,p in [(x,''),(h,'fit_')]:
                pk,powr=field_grid(design,y,t.year_offset.to_numpy())
                for z,test in [('peak',pk),('power',powr)]:
                    equal([r[m+'_'+p+z] for m in ['median','weighted']],test,1.e-5)
    for dat in [entries,field]:
        assert ((dat.accepted+dat.dropped)==dat.pre_cut).all() and dat.dropped.min()>=0
        assert (dat.count_delta==dat.pre_cut-dat.catalog_good).all()
    print('Field cuts and direct fits',v.source_id.nunique(),'sources,',len(v),'scans. Period checks',len(first),'stars.')

def summaries():
    a=load('alignments')
    e=load('alignment_summary')
    f=load('faint_field_summary')
    assert len(a)==723 and a.source_id.is_unique
    for d in e.itertuples():
        sel=a.G.lt(6) if d.run=='both_bright' else a.run.eq(d.run)
        b={'G<3.81':a.G.lt(3.81),'G<4':a.G.lt(4),'G>=6':a.G.ge(6),'G<6':a.G.lt(6)}.get(d.band,a.band==d.band)
        part={'central':a.center,'adjacent':~a.center,'350_380':a.near}[d.period]
        q=a[sel&b&part&a.status.eq('ok')]
        assert len(q)==d.n and (q.C>0).sum()==d.pos and (q.S>0).sum()==d.pos_s
        assert ((q.C>0)==(q.S>0)).sum()==d.agree
        equal(q.C.median(),d.median)
        equal(np.median(np.abs(q.C)),d.median_abs_C)
        equal(np.median(np.abs(q.S)),d.median_abs_S)
        assert (q.period.ge(350.) & q.period.lt(380.)).sum()==d.n_near
        equal((q.delta*1.e3-q.parallax_oa_minus_single_pred_uas).abs().median(),d.med_abs_resid)
    # Link the printed counts to all selected sources, including coverage failures.
    for code,n,positive,agree,near in [('main',320,161,278,103),('supp',56,35,55,42)]:
        x=a[(a.G>=6)&a.center&(a.run==code)]
        assert len(x)==n and x.status.eq('ok').all()
        assert x.C.gt(0).sum()==positive and x.near.sum()==near
        assert (x.C.gt(0)==x.S.gt(0)).sum()==agree
    fstars=load('field_stars')
    ok=fstars.status.eq('ok')
    assert ok.sum()==451 and fstars.loc[ok,'visits'].sum()==36138
    assert fstars.loc[~ok,'visits'].lt(20).all() and fstars.loc[~ok,'G'].ge(18).all()
    assert fstars.pre_cut.sum()==319397 and fstars.dropped.sum()==330
    for k in ['orbit_stars','field_stars']:
        assert load(k).count_delta.eq(0).all()
    assert load('orbit_stars').visits.sum()==48559
    for d in f.itertuples():
        z=fstars[fstars.band==d.band]
        q=z[z.status=='ok']
        assert len(z)==d.selected and len(q)==d.n
        assert (q[d.method+'_offset']<0).sum()==d.negative
        equal(q[d.method+'_offset'].median(),d.median)
        assert (q[d.method+'_peak'].ge(310)&q[d.method+'_peak'].lt(410)).sum()==d.before
        assert (q[d.method+'_fit_peak'].ge(310)&q[d.method+'_fit_peak'].lt(410)).sum()==d.after
    pairdata=load('faint_pairs')
    for d in load('faint_pair_summary').itertuples():
        z=pairdata[(pairdata.band==d.band)&(pairdata.method==d.method)]
        y=z[d.stat].dropna()
        assert len(z)==d.stars and len(y)==d.n and (y>0).sum()==d.positive
        assert z.all_pairs_n.sum()==d.pairs
        equal(y.median(),d.median)
    print('Checked magnitude summaries, paired contrasts and both visit reductions.')

def main():
    if sys.flags.optimize:raise SystemExit('Use Python without -O')
    plans()
    velocity()
    bright()
    sky()
    visits()
    summaries()
    from inputs import plan
    files=json.loads((HERE/'sources.json').read_text())['files']
    assert {k:r['url'] for k,r in files.items()}==plan()
    print('Extension checks complete.')
if __name__=='__main__':main()
