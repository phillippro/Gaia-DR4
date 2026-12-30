"""Full-field astrometry in the nonlinear host fit, with independent
visit scatter and latent offsets shared by every GRAVITY image in a year.
The proxy ellipses are used *only* to choose integration coordinates.
"""
from draws import *
from sample import Posterior,run
from omissions import add
from scipy.ndimage import map_coordinates
import sys
assert os.environ['BD_LINKS']=='surface'
lib.field_image.argtypes=[ptr,ptr,ptr];lib.field_image.restype=dbl
lib.field_at.argtypes=[ptr,ct.c_int,dbl,dbl,dbl];lib.field_at.restype=dbl
# Published dates entering the original reference. The very first c
# epoch was withheld there. Re-introduce its independent likelihood
# only in the sets that ask for it. A suffix specifies the imaged body.
NEW_B='58681 58708 60428 60461 60462 60485 60491 60509 60515 60516'.split()
NEW_C='59485c 59504c 59721c 60491c'.split()
ORIGINAL_B=sorted(NEW_B+['59453','60127','60834'])
ORIGINAL_C=NEW_C[:3]
EXTRA_C=['59454c','60127c','60462c','60465c','60491c','60834c']
ALL206=sorted(ORIGINAL_B+ORIGINAL_C+EXTRA_C)
assert len(ALL206)==len(set(ALL206))==22
PUBLISHED206=sorted(ORIGINAL_B+ORIGINAL_C+['59454c'])
assert len(set(PUBLISHED206))==17
# Use refined patches only for explicitly tested, isolated modes. The
# fallback over a whole field is chosen before evaluating any orbit.
PATCH_B=['60428','60461','60462','60491','60509','60515']
PATCH_C=['59485c','59504c']
BRACKET_LAWS=('brackets','careful','files','close')
ONE_FILE_SET=['58681','58708','59453']
PRE19=['58681','58708']
DENSE_B=['60516']
LATE206=[n for n in ALL206 if n not in PRE19]
def release(k,n):
    if k=='206893':
        if n in NEW_B:return 'h206'
        if n in NEW_C:return 'j206'
    return {'60127c':'206c','59454c':'c206','60462c':'c206','60465c':'c206','60127':'206','59453':'b206','60834':'b206','60834c':'c206'}.get(n,k)
def setup(key):
    return {
     'sep':('13724',['59840']), 'short':('13724',['60132']),
     'first':('13724',['59840','60132']),
     'three':('13724',['59840','60131','60132']),
     'all':('13724',['59840','60131','60132','60154']),
     'late':('13724',['60131','60132','60154']),
     'outer':('13724',['59840','60154']),
     'jul':('206893',['60127']),
     'augjul':('206893',['59454c','60127']),
     'marginal':('206893',['59454c','60127','60127c']),
     'postB':('206893',['59454c','60127','60127c','60834']),
     'paired':('206893',['59454c','60127','60127c','60834','60834c']),
     'allpairs':('206893',['59453','59454c','60127','60127c','60834','60834c']),
     'bracket':('206893',['59453','59454c','60127','60127c']),
     'cal':('4747',['59802','59804','60146']),
     'cal2':('4747',['59802','60146']),
     'complete206':('206893',['59453','59454c','60127','60127c','60462c','60465c','60834','60834c']),
     'original206':('206893',sorted(ORIGINAL_B+ORIGINAL_C)),
     'published206':('206893',PUBLISHED206),
     'archive206':('206893',ALL206),
     'no19':('206893',LATE206),
     'paper19':('206893',LATE206),
     'without25':('206893',[n for n in ALL206 if not n.startswith('60834')]),
     'early206':('206893',['59453','59454c','60127','60127c','60462c','60465c']),
     'hr7672':('190406',['59827','60146h','60176']),
     'hrpair':('190406',['59827','60176']),
     'h72946':('72946',['59244','59604']),
     'h72946plus':('72946',['59244','59604','60023']),
     'h984':('984',['59876']),
     'h984plus':('984',['59876','59454']),
     'h984early':('984',['59454'])
    }[key]
# Named nights enter only as deletion diagnostics. Selection used
# the fitted residuals, so these are not fresh detection experiments.
DELETIONS={('h72946','drop09'):('adapt','SOPHIE',54953.8455),
           ('h72946','drop12'):('adapt','SOPHIE',56283.1289),
           ('cal','drop13'):('main','KECK2',56507.64205)}
def config_map(key,which='main',center=0):
    k,dates=setup(key);d=config(k)
    if (key,which) in DELETIONS:
        which,label,night=DELETIONS[key,which]
        mask=(d['ins'][d['ii']]==label)&(abs(d['tr']-night)<2.e-6)
        assert mask.sum()==1,(key,label,night)
        for v in ['tr','yr','er','ii']:d[v]=d[v][~mask]
        assert len(np.unique(d['ii']))==len(d['ins'])
    if key=='no19':
        from joint import omit_image
        omit_image(d,[58681.392,58708.160])
    if key=='without25':
        from joint import omit_image
        omit_image(d,60834.317)
    d.update(surfaces={},era=True,free_era=True)
    if key in ('original206','published206','archive206','without25'):
        present={str(int(t))+('' if bb else 'c') for t,bb,c in zip(d['ti'],d['bb'],d['cams']) if c=='GRAVITY'}
        assert present==set((ORIGINAL_B+ORIGINAL_C))-(set(['60834']) if key=='without25' else set())
        assert present<=set(dates)
    case=which if which in {'hot','fine','sharp'} else 'main'
    bad={'loose':.5,'trust':.01}.get(which,.1)
    for n in dates:
        actual=case
        if which in ('dense','precise','tight') and n in ('60127','60146','60834','59453'):actual=which
        elif which=='tight':actual='sharp' if n=='59454c' else 'main'
        if which in ('adapt','resolve') and n in ('59453','60127','60834','59827','60146h','60176','59244','59604','59454'):actual=which
        if k=='206893' and which in ('adapt','resolve') and n in PATCH_B+PATCH_C:actual=which
        if k=='206893' and which in BRACKET_LAWS and n in PATCH_C:actual='adapt'
        if k=='206893' and which=='resolve' and n in ('60485','58681'):actual='fine'
        if k=='206893' and which in ('adapt','resolve') and n=='58708':actual='fine'
        if k=='206893' and which in ('adapt','resolve') and n in DENSE_B:actual='precise' if which=='adapt' else 'tight'
        if which in BRACKET_LAWS and not n.endswith('c'):
            if k not in ('206893','4747','190406','72946'):raise ValueError(k)
            actual='brackets' if k=='206893' and which=='files' and n in ONE_FILE_SET else which
        code=release(k,n)+'_'+n+'_'+actual
        with open(D/'gravity'/'astrometry'/('tile_'+code+'.csv')) as f:
            raw,=csv.DictReader(f)
        def col(*names):return np.array([float(raw[x]) for x in names])
        assert raw['night']==n and raw['case']==actual
        a=col('side','sw','E0','N0','step','logmin','dlog','minimum')
        t=float(raw['mjd']);bb=not n.endswith('c')
        assert int(t)==int(n[:5])
        sel=np.flatnonzero((d['cams']=='GRAVITY')&(d['ti'].astype(int)==int(t))&(d['bb']==bb))
        if k=='13724':
            # Approximate historical predictions are a second *proposal*. The
            # same full support, Jacobian and data are used in all estimates.
            approx=np.array([-183.,181.]) if n=='59840' else np.array([-179.,211.+.1*(t-60132.)])
            scale=1.5 if center==1 else .72
        elif len(sel):
            approx=d['xy'].reshape(-1,2)[sel[0]]
            scale=.45 if center==1 else .20
        elif n=='60127c':
            approx=np.array([45.,-59.]);scale=2.
        elif n=='60834c':
            # The field is much wider than the orbit prediction. Only
            # the sampler coordinates use this pre-measurement forecast.
            approx=np.array([-13.5,57.3]);scale=3.5
        elif n in ('60462c','60465c','60491c','60023') or (k=='984' and n=='59454'):
            # Approximate historical positions anchor the chart only.
            # The independent field finder covers the orbit and fiber.
            approx=np.array({'60462c':[67.54,19.68],'60465c':[67.30,20.38],'60491c':[67.35,21.66],
                             '60023':[153.2,-32.7],'59454':[182.,177.]}[n])
            scale=3.5
        elif n=='59804':
            approx=np.array([-275.,-432.]);scale=.7
        else:
            approx=col('xpeak','ypeak');scale=.3
        xy=col('xpeak','ypeak') if center==0 and n not in ('60127c','60834c','60462c','60465c','60491c','60023','59454') else approx
        if k=='206893' and n in PRE19:
            # The independently fitted raw fields can peak many fringes
            # away. Stabilise the proposal without choosing a likelihood
            # mode, retaining both the full field and the outlier branch.
            assert len(sel)==1
            xy=approx;scale=[1.2,2.0,.85][center]
        if center==2:scale*=1.55
        C=np.eye(2)*scale**2
        if not len(sel):
            i=len(d['ti']);add(d,t,xy,C,isB=bb)
        else:
            i,=sel;d['ti'][i]=t
            if not np.all(d['keep'][2*i:2*i+2]):
                # The published MJD 59604 north coordinate is masked. Its
                # 2D replacement comes solely from raw complex visibilities.
                assert (k,n)==('72946','59604') and d['keep'][2*i]
                d['keep'][2*i:2*i+2]=True
            d['xy'][2*i:2*i+2]=xy.copy();d['ci'][2*i:2*i+2,2*i:2*i+2]=C
        assert d['cams'][i]=='GRAVITY' and i not in d['surfaces']
        d['surfaces'][i]=(D/'outputs'/'tiles'/(code+'.npy'),np.r_[a,bad])
        # Every affected body and night enters exactly once, even when
        # another body was measured in the same year or on the same date.
        assert np.sum((d['cams']=='GRAVITY')&(d['ti'].astype(int)==int(t))&(d['bb']==bb))==1
    assert len(d['surfaces'])==len(dates)
    if key in ('original206','published206','archive206','without25'):
        assert set(d['surfaces'])==set(np.flatnonzero(d['cams']=='GRAVITY'))
    if key in ('no19','paper19'):
        extra=set(np.flatnonzero(d['cams']=='GRAVITY'))-set(d['surfaces'])
        assert {str(int(d['ti'][i])) for i in extra}==(set(PRE19) if key=='paper19' else set())
        assert len(d['surfaces'])==20
    return d
def direct(m,i,x,y,s):
    _,p=m.d['surfaces'][i]
    n,b,E,N,h,l,d,r,eta=p
    X=(x-E)/h;Y=(y-N)/h
    if min(X,Y)<-.5 or max(X,Y)>n-.5:return np.log(eta)
    q=(np.log(np.hypot(r,s))-l)/d
    a=map_coordinates(m.buffers[i],np.array([[q,Y,X]]).T,order=3,
             prefilter=False,mode='reflect',output=np.float64)[0]
    return np.logaddexp(np.log(eta),np.log(1.-eta)+a)
def dense(m,y,s):
    d=m.d;z=y[:len(d['xy'])].reshape(-1,2).copy()
    C=d['ci'].copy()
    C+=np.diag(np.repeat(np.where(m.isgr,s[0],s[1])**2,2))
    for c in np.unique(m.cam):
        use=m.cam==c
        if c in m.slots:
            slot=m.slots[c];z[use]+=s[4]*s[6+m.nj+2*slot:8+m.nj+2*slot]
        else:C+=np.kron(np.outer(use,use),np.eye(2))*(s[4 if m.isgr[use][0] else 5]**2)
    ok=d['keep'].copy();val=0.
    for i in d['surfaces']:
        val+=direct(m,i,*z[i],s[0])
        ok[2*i:2*i+2]=False
    a=C[np.ix_(ok,ok)]
    b=(z.ravel()-d['xy'])[ok]
    return val-.5*(np.linalg.slogdet(a)[1]+b@np.linalg.solve(a,b))
def check_model(key,which):
    k,dates=setup(key);rng=np.random.default_rng(524123)
    rows=[]
    for rep in range(3):
        d=config_map(key,which,rep)
        m=Model(k,data=d)
        jac=Posterior(m,['B','AB',''][rep]).verify(24)
        for j in range(96):
            s=np.r_[m.standard,rng.normal(size=m.nshift)]
            s[0]=np.exp(rng.uniform(np.log(.003),np.log(3.)))
            s[4]=np.exp(rng.uniform(np.log(.003),np.log(.50)))
            if j<2:s[0]=[.003,3.][j]
            y=m.y.copy();y[:len(d['xy'])]+=rng.normal(0.,.3,len(d['xy']))
            loc=0.
            for i,(_,p) in d['surfaces'].items():
                e=p[2:4]+p[4]*rng.uniform(-1.,p[0],2)
                a=lib.field_at(m.ptr,i,*e,s[0]);z=direct(m,i,*e,s[0])
                loc=max(loc,abs(a-z))
                if j%3==1:y[2*i:2*i+2]=e
                if j%3==2:y[2*i:2*i+2]+=80.
            g=lib.field_image(m.ptr,addr(y),addr(s));v=dense(m,y,s)
            assert loc<1.e-6 and abs(g-v)<1.e-6,(g,v,loc,j)
            rows.append(dict(key=key,case=which,rep=rep,j=j,shift=m.nshift,jac=jac,
                        floor=s[0],annual=s[4],combined=g,reference=v,error=abs(g-v),interp=loc))
    write('mapcheck_'+key+'_'+which,rows)
    print(key,which,len(rows),max(r['error'] for r in rows),max(r['interp'] for r in rows),flush=True)
def folder(key,which):return 'mapfit_'+key+'_'+which
def fit(key,which,i,live=620):
    rep,j=divmod(i,5)
    k,dates=setup(key);d=config_map(key,which,rep%3)
    seed=860145+10000*int(dates[0][-3:].rstrip('ch'))+1000*len(dates)+100*['main','trust','loose','fine','hot','sharp','dense','precise','tight','adapt','resolve','brackets','careful','files','close','drop09','drop12','drop13'].index(which)+i
    if (key,which) in DELETIONS:seed+=270000000
    if which in BRACKET_LAWS:seed+=500000000
    extension=['complete206','early206','hr7672','hrpair','h72946','h72946plus','h984','h984plus','h984early','original206','published206','archive206','without25','no19','paper19']
    if key in extension:seed+=12000000*(1+extension.index(key))
    run(k,j,seed,live+60*(rep%3),['rwalk','rslice','rwalk'][rep%3],
        [1.,.95,1.04][rep%3],'base',None,folder(key,which),.10,52,data=d,hill=.4)
if __name__=='__main__':
    if sys.argv[1]=='check':check_model(*sys.argv[2:])
    else:fit(sys.argv[1],sys.argv[2],int(os.environ['SLURM_ARRAY_TASK_ID']),int(sys.argv[3]))
