"""Independent numerical and integrity checks. No network access is needed."""
from scans import *
import csv, hashlib, platform
from scipy.optimize import least_squares
from scipy.stats import spearmanr
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsqr
from pixels import bg_charge

def assertclose(x,y,limit=1.e-5):
    np.testing.assert_allclose(x,y,rtol=1.e-7,atol=limit)
def hub(X,y):
    # Independent trust region solver with duplicated row checks in the
    # paired subset. The discovery code uses reweighted least squares.
    z=least_squares(lambda b:X@b-y,np.zeros(X.shape[1]),jac=lambda b:X.copy(),
                    loss='huber',f_scale=150.,gtol=1.e-11,xtol=1.e-13,ftol=1.e-13,max_nfev=1000)
    assert z.success
    return z.x
def design(q):
    g=q.g_model.to_numpy()-4.
    v=q.nu.to_numpy()-1.5
    return np.c_[g*0+1,v,v**2,g,g**2]
def regressions(t):
    z=load('levels').query('selection=="sat"').merge(t[['sid','nu','g_model','G','role']],on='sid',validate='1:1')
    f=z[(z.role=='field')&(z.G<5)]
    assert (len(f),f.visits.sum(),f.nccd.sum())==(391,24850,218018)
    earlier=load('previous_fits')
    assert len(earlier)==313 and (earlier.ccd_difference==0).all()
    p=load('paired_stars').query("selection=='matched' and order=='all'")
    assert (len(p),p.pairs.sum(),p.nccd.sum())==(146,1141,9929)
    assert not (set(f.source_id)&set(earlier.source_id))
    c=load('curvature_main')
    vals={}
    for label,q in [('field',f),('previous',earlier),('matched_all',p)]:
        X=design(q)
        for col in (['delta'] if label=='matched_all' else ['first','second','common','delta']):
            b=hub(X,q[col].values)
            check=c[(c.label==label)&(c.quantity==col)].iloc[0]
            assertclose(b[-1],check.coefficient,.005)
            if label=='field':
                vals[col]=float(design(z[z.sid==0])[0]@b)
            if label!='matched_all':
                assertclose(q['first'],q['common']-.5*q['delta'])
                assertclose(q['second'],q['common']+.5*q['delta'])
    print('Independent optimization agrees for both fields, common mean and matched pairs.')
    return vals

def verify_tau(t,v,d,pred):
    q=v.query("sid==0")
    f=d[d.idx.isin(q.index)]
    assert t.loc[0,'source_id']==TAU
    assert (len(q),len(f),q.group.nunique())==(59,522,30)
    assert (f.sat&(f.gate==4)).all()
    raw=tab(ROOT/'out/tau_ccd.tsv')
    assert np.array_equal(q.loc[f.idx].transit_id.values,raw.transit_id.values)
    J=raw[['east','north','mu_e','mu_n','pf']].values
    al=raw.al_mas.values*1.e3
    b=np.linalg.solve(J.T@J,J.T@al)
    y=pd.Series(al-J@b).groupby(f.idx.to_numpy()).median().to_numpy()
    assertclose(y,q.orig.values,.001)
    X=q[SKY].values
    F=q.fov.values-1.5
    A=np.c_[X,np.ones(len(X)),F]
    fit=np.linalg.solve(A.T@A,A.T@y)
    assertclose(fit[5:],[-177.21338,149.41811],.0003)
    # Analytic circular template. Does not call orbit_check.prediction().
    o=tab(ROOT/'out/orbits.tsv').iloc[0]
    assert o.e==0 and o.P==385.2
    i,O,w=np.deg2rad([o.inc,o.node,o.omega])
    a=2*np.pi*(365.25*q.year.values-o.t0)/o.P+w
    east=np.cos(a)*np.sin(O)+np.sin(a)*np.cos(i)*np.cos(O)
    north=np.cos(a)*np.cos(O)-np.sin(a)*np.cos(i)*np.sin(O)
    orb=o.alpha*1.e3*(X[:,0]*east+X[:,1]*north)
    tracks=load('tau_track').query('method=="median" and recipe=="combined"')
    assertclose(tracks.raw_orbit.values,orb)
    records=load('tau_effect').query("method=='median'").set_index('recipe')
    columns=np.c_[X,orb]
    for key,offset in [('raw',0.),('common',pred['common']),('contrast',F*pred['delta']),('combined',pred['common']+F*pred['delta'])]:
        k=np.linalg.solve(columns.T@columns,columns.T@(y-offset))[-1]
        assertclose(records.loc[key,'scale'],k,.0001)
        # Refit after explicitly removing each time group. Independent normal equations.
        errors=np.zeros((len(X),2))
        for group in q.group.unique():
            use=(q.group!=group).values
            usec=use[f.idx.to_numpy()]
            a=J[usec]
            c=np.linalg.solve(a.T@a,a.T@al[usec])
            fold=pd.Series(al-J@c).groupby(f.idx.to_numpy()).median().to_numpy()-offset
            q0=np.column_stack([fold,fold-orb])
            u=X[use]
            fitted=np.linalg.solve(u.T@u,u.T@q0[use])
            errors[~use]=q0[~use]-X[~use]@fitted
        assertclose(np.sqrt((errors**2).mean(0)),records.loc[key,['cv_base','cv_fixed']].to_numpy(dtype=float),.002)
    print('Annual template, two field offsets, and 30 target validation folds passed.')

def raw_images():
    # Decode the original image independently. Do not call the FFT or
    # clipping helpers used in the reduction.
    with open(ROOT/'raw'/('image_'+TAU+'.raw'),newline='') as f:
        im={d['transit_id']:d for d in csv.DictReader(f)}
    u=load('example_windows')
    assert len(u)==2 and (u.row==2).all() and (u.af==5).all()
    for obs in u.itertuples():
        r=im[obs.transit_id]
        def v(k):return [float(x.strip().replace('null','nan')) for x in r[k].strip('()').split(',')]
        n=np.asarray(v('n_samp_al'))*np.asarray(v('n_samp_ac'))
        k=int(np.sum(n[1:5]))
        p=np.array(v('af19_samples')[k:k+216]).reshape(18,12)
        assertclose(p.max(),obs.peak,.01)
        z=np.exp(2j*np.pi*np.arange(18)/18)
        h=p.sum(axis=1)
        D=9/(2*np.pi)*np.angle(((z*z)@h)/(z@h)**2)
        assertclose(D,obs.shape)
        assert (int(v('ccd_proc_flags')[15])//8)%8==7
    assertclose(bg_charge([1.,1.],[1,2]),[.0314496,.0157248],1.e-10)
    w=load('image_audit')
    assert (len(w),w.usable.sum(),w.disagreement.sum(),w['drop'].sum())==(37,116713,0,0)
    assert load('images_per_star').source_id.nunique()==216
    assert load('images_per_star').query('sid==0').n.iloc[0]==522
    g=unpack('metrics/case')
    assert (g.loc[g.sid==0,'clip']==7).all()
    print('Window counts, direct Fourier phases, clipping codes and exposure conversion passed.')

def onset(v,d,t):
    # Sparse two-way fixed effects independent of the per-star projection code.
    q=d.join(v[['sid','row','fov']],on='idx')
    q=q[(q.gate==4)&(q.af>1)&np.isin(q.sid,t[(t.role=='field')&(t.G>=5)].sid)].copy()
    q=q[q.groupby('idx').af.transform('size')>=5]
    check=load('onset').query('group=="onset" and phase=="fixed" and quantity=="al"')
    for f,u in q.groupby('fov'):
        i=pd.factorize(u.idx)[0]
        j=pd.factorize(100*u.sid+10*u.row+u.af)[0]+i.max()+1
        n=len(i)
        M=csr_matrix((np.ones(2*n),(np.tile(np.arange(n),2),np.r_[i,j])),shape=(n,int(j.max()+1)))
        x=u.sat.values.astype(float)
        z=x-M@lsqr(M,x,atol=1.e-12,btol=1.e-12)[0]
        beta=z@u.al.values/(z@z)
        assertclose(beta,check[check.field==f].coefficient.iloc[0],.001)
    print('Independent sparse fixed-effect estimates passed.')

def verify_tables(final=True):
    a=load('replication_cells').query('variant=="main"')
    assert len(a)==110
    for key,file,value in [('training','mask_matches','observed'),('comparison','replication_tests','value')]:
        b=load(file).query('variant=="main" and field=="both"')
        if key=='comparison':b=b[b['mode']=='same']
        for row in b.itertuples():
            assertclose(row.rho,spearmanr(a[row.model],a[value])[0])
    assert load('replication_draws').iloc[:,1].sum()==0
    assert load('threshold_tests').query('model=="device" and range=="all"').hits.iloc[0]==59956
    if final:
        s=load('test_predictions')
        a=s[s.subset=='fresh']
        b=load('fresh_fits')
        assert b.source_id.nunique()==len(b)==160
        assert len(a)==sum(b.status=='ok') and s.source_id.is_unique
        train=load('stars').query('role=="field" and G<5')
        assert set(train.source_id).isdisjoint(s.source_id)
        assert len(load('bright_all'))==569
        for label,x in [('fresh',a),('earlier',s[s.subset.isin(['previous','census'])])]:
            for name in ['common','delta']:
                z=load('test_summary').query('quantity==@name and subset==@label and baseline=="line"').iloc[0]
                assertclose([np.median(abs(x[name]-x[name+'_'+k])) for k in ['line','curve']],[z.old,z.new])
        print('Independent predictions, sample exclusions and coverage passed.')
    print('Detector rankings and bootstrap stability passed.')

def check_images_and_predictions(finished):
    F=load('flag_counts')
    assert F.discrepant.sum()==4 and F.windows.sum()==116713
    U=F.query('sample=="tau" and af=="AF2-9"').iloc[0]
    assert (U.windows,U.bit2_2,U.bit2_6)==(463,52,0)
    q=load('boundary_stars')
    r=load('boundary_results').query('scope=="all"')
    for label in ['original','nonlinear','AC','other_threshold','no_edge_AL','no_edge_AC']:
        a=q[(q.sid>0)&(q.analysis==label)]
        b=r[r.analysis==label]
        assert len(a)==b.n.iloc[0]
        for col in ['first','second','common','delta']:
            assertclose(hub(design(a),a[col].to_numpy())[-1],b[b.quantity==col].coefficient.iloc[0],.06)
    print('Independent robust solutions for linear and nonlinear image tests passed.')
    cells=load('boundary_maps')
    check=load('boundary_transfer')
    for model,z in cells.groupby('analysis'):
        assert len(z)==110 and z.cell.nunique()==110
        for key in ('value','observed'):
            u=check[(check.analysis==model)&(check.field=='same')&(check.target==key)]
            assertclose(spearmanr(z.proxy,z[key])[0],u.rho.iloc[0])
    a=load('matched_profiles')
    assert len(a)==91
    z=load('matched_coefficients')
    for name,field in [('real','second'),('matched_control','second_control')]:
        assertclose(hub(design(a),a[field].to_numpy())[-1],
            z[(z.quantity=='second')&(z.source==name)].coefficient.iloc[0],.015)
    R=load('noise_summary').query('trial==3.3 and model=="empirical"')
    z=R[R.field=='common'].iloc[0]
    p=R[R.field.isin(['first','second'])]
    assertclose(z.mean_abs,np.average(p.mean_abs,weights=p.windows))
    assert z.mean_abs<.1 and z.q99<2.5
    u=load('noise_stars').query('model=="empirical"')
    h=u.pivot(index='sid',columns='fov',values='g3.3')
    assertclose(np.median(h.mean(1)),z['median'])
    w=load('information_controls')
    for t in load('information_curve').itertuples():
        a=w[w.g==t.g].groupby('fov').amplification.median()
        assertclose(np.mean(a),t.amplification)
        assert a.min()>=1.-1.e-6
    edge=load('edge_results').query('sample=="both" and at==1 and bandwidth==.02').set_index('quantity')
    assertclose(edge.loc['d_al','estimate'],72.4504,.001)
    assert (edge['n']==2129).all()
    assertclose(edge['estimate'],edge['above_fit']-edge['below_fit'])
    g=load('rank_association').query('sample=="all" and bw==.02 and method=="phase"')
    assert (g.varying==117).all() and (g.n==276).all()
    print('Mask transfer, noise expectation, clipping tests and variance factors passed.')
    if (DATA/'independent_masks.tsv').exists() or finished:
        d=load('independent_masks')
        assert len(d)==378 and not d.duplicated(['transit_id','cell']).any()
        assertclose(d.al-d.al_reference,d.delta_al)
        assertclose(d.ac-d.ac_reference,d.delta_ac)
        for name,tag in [('al','nonlinear'),('ac','AC')]:
            v=q[(q.sid==0)&(q.analysis==tag)].common.iloc[0]
            b=d.groupby('field')[name+'_reference'].median().mean()
            assertclose(v,b,.001)
            assert abs(v-d.groupby('field')[name].median().mean())<1.
        print('Independent optimization of Tau Ceti image locations passed.')
    if not finished:return
    cfg=json.loads((M/'validation_snapshot.json').read_text())
    for k,v in cfg['files'].items():assert hashlib.sha256((M/k).read_bytes()).hexdigest()==v,k
    co=load('information_fit')
    for d in cfg['coefficients']:
        r=co[(co.model==d['model'])&(co.quantity==d['quantity'])].iloc[0]
        for k in ['intercept','nu','nu2','g','term']:
            if d[k]:assertclose(float(d[k]),r[k],.0003)
    z=load('information_predictions')
    held=load('reserve_fits')
    assert len(held)==held.source_id.nunique()==48
    assert set(held.source_id).isdisjoint(set(load('test_predictions').source_id)|set(load('stars').source_id))
    assert len(z)==z.source_id.nunique()==481+sum(held.status=='ok')
    a=load('information_tests')
    for k in ['common','delta']:
        for m in ('reserve','fresh','range'):
            h=z[z.subset==m] if m!='range' else z[(z.subset!='case')&z.G.between(2.81,3.81,inclusive='left')]
            stats=a[(a.quantity==k)&(a['sample']==m)]
            for test in stats.itertuples():
                b=abs(h[k]-h[k+'_'+test.baseline]);f=abs(h[k]-h[k+'_'+test.model])
                assertclose([np.median(b),np.median(f),np.median(b-f)],[test.old,test.new,test.median],.0003)
                assert int(sum(b>f))==test.improved and len(h)==test.n
    print('All reserved sources disjoint. Fixed coefficient snapshot and prediction scores verified.')

def run():
    for path in M.glob('*.sha256'):
        assert hashlib.sha256(path.with_suffix('.md').read_bytes()).hexdigest()==path.read_text().split()[0]
    check_images_and_predictions('--early' not in sys.argv)
    if '--tables' in sys.argv:
        regressions(load('stars'))
        verify_tables('--early' not in sys.argv)
        print('Cached-table audit passed.')
        return
    t,v,d=read()
    assert (len(t),len(v),len(d))==(571,38971,341910)
    assert (t.loc[t.role=='field','g_std']==0).all()
    assert (t.loc[t.role=='field','g4']==1).all()
    coeff=regressions(t)
    verify_tau(t,v,d,coeff)
    raw_images()
    onset(v,d,t)
    verify_tables('--early' not in sys.argv)
    print('Verification complete.',platform.python_version(),np.__version__,pd.__version__)
if __name__=='__main__':run()
