"""One likelihood for different-season or atmosphere-template shifts of CD-35 2722 B.

H maps one velocity per observing night to every usable wavelength segment.
Measurement errors are per segment. Correlations are Gaussian random effects.
Compress using C=(H' R^-1 H)^-1 and y=C H' R^-1 x. This is exact up to a
model-independent constant even if we subsequently add arbitrary same-night
jitter or correlate nights. Only compare odds WITHIN one data reduction.
"""
from evidence import *
from scipy.linalg import solve_triangular
from collections import Counter
from functools import lru_cache
def indicator(key):
    k=np.unique(key,return_inverse=True)[1].ravel()
    return np.eye(1+k.max())[k]
def inputs(tag):
    nights=read('epochs')
    keep=[]
    synthetic=tag.startswith('segBT')
    basis=tag[3:] if tag in ('segBT17','segBT19','segBT78','segBT97','segBTspin') else 'BT'
    for a in read('measure_'+basis if synthetic else 'disjoint'):
        i=int(a['index']);h=int(a['h']);night=nights[i];s=int(night['season'])
        assert a['date']==night['date'] and s==int(a['season'])
        if not int(night['valid']):continue
        # For season 3 use a fixed, different season as the template.
        if not synthetic and int(a['template'])!=(2 if s==1 else 1):continue
        if tag=='seg21' and not int(night['published']):continue
        if synthetic:
            assert int(a['template'])==0
            if not (.25<float(a['amp'])<1.8 and float(a['shift_err'])<1.2 and float(a['cal_se'])<.70):continue
            if float(a['significance'])<12. or abs(float(a['last_dv']))>.03:continue
            if tag=='segBTshort' and h<9:continue
            if tag=='segBTlong' and h>=9:continue
        else:
            if float(a['trans'])!={'seg78':.78,'seg97':.97}.get(tag,.90):continue
            if not (.35<float(a['amp'])<1.8 and float(a['shift_err'])<2. and float(a['cal_se'])<.70):continue
        # Original diagnostic IDs are historical. In these H spectra h=0:8
        # ('segblue') is LONG wavelength and h=9:20 ('segred') SHORT.
        if tag=='segblue' and h>=9:continue
        if tag=='segred' and h<9:continue
        if tag.startswith('segdrop') and h%3==int(tag[-1])-1:continue
        keep.append(a)
    x=column(keep,'index').astype(int)
    counts=Counter(x)
    data=[r for r in keep if counts[int(r['index'])]>=3]
    i=column(data,'index').astype(int)
    dates=np.unique(i)
    assert len(dates)>=16
    d=[nights[j] for j in dates]
    t=column(d,'bjd');v=column(data,'shift')*1000.
    assert np.all(np.diff(t)>0.) and len({(r['index'],r['h']) for r in data})==len(data)
    err=np.hypot(column(data,'shift_err'),.55*column(data,'cal_se'))*1000.
    h=column(data,'h').astype(int);det=h%3;o=h//3
    H=indicator(i)
    oc=column(data,'template').astype(int)
    c=column(data,'cal_se')*1000.
    rvtemp=indicator(oc*100+h)
    design={'template_segment':500.*rvtemp,
            'detector_night':60.*indicator(i*3+det),
            'order_night':45.*indicator(i*7+o),
            'template':1000.*indicator(oc)}
    if synthetic:
        # A common external model. No season-specific empirical template.
        # Per-segment zero points absorb line-list offsets of several km/s.
        design['template_segment']*=20.
        if tag=='segBTcolour':
            z=column(d,'BERV')
            design['wave_slope']=((z-z.mean())/z.std()).dot(H.T)[:,None]*indicator(h)*250.
            design['season_segment']=indicator(column(data,'season')*100+h)*200.
        if tag=='segBTsoft':
            design['detector_night']*=3.
            design['order_night']*=3.
            design['wave']=c[:,None]*indicator(i*3+det)
    if tag=='segsoft':
        # An additional correlated wavelength error within each detector.
        design['wave']=.55*c[:,None]*indicator(i*3+det)
        design['detector_night']*=2.
        design['order_night']*=2.
    if tag=='segbase':
        design={k:v for k,v in design.items() if k.startswith('template')}
    if tag=='segcolour':
        z=column(d,'BERV')
        u=(z-z.mean())/z.std()
        design['berv_separate']=u.dot(H.T)[:,None]*indicator(h)*200.
        design['season_segment']=indicator(column(data,'season')*100+h)*160.
    if tag=='segfree':
        design['template_segment']*=10.
        design['template']*=10.
    X=np.column_stack(list(design.values()))
    R=np.diag(err**2)+X@X.T
    return d,data,H,v,R
def compress(tag,check=False):
    if tag.startswith('segSp'):
        from basis_gls import supplied
        assert not check
        return supplied(tag)
    prefix,sep,cut=tag.partition('hold')
    d,data,H,x,R=inputs(prefix)
    if sep:
        # Third season alone did not train any template. Exclude its
        # actual segments before the regression, not after compression.
        assert cut=='3' or (prefix.startswith('segBT') and cut in ('1','2'))
        a=column(d,'season')!=int(cut)
        b=column(data,'season')!=int(cut)
        assert np.all((H@a.astype(float)>0.)==b)
        assert not np.any(column(data,'template')==3)
        d=[r for j,r in enumerate(d) if a[j]]
        data=[r for j,r in enumerate(data) if b[j]]
        H,x,R=H[b][:,a],x[b],R[b][:,b]
        if prefix.startswith('segBT'):assert len(d)==[11,13,20][int(cut)-1]
        else:assert len(d)==20 and len(data)<408
    L=np.linalg.cholesky(R)
    B=solve_triangular(L,H,lower=True);r=solve_triangular(L,x,lower=True)
    U,G=np.linalg.qr(B,mode='reduced')
    C=np.linalg.inv(G);C=C@C.T
    y=np.linalg.solve(G,U.T@r)
    off=-.5*(np.linalg.norm(r-B@y)**2+2*np.log(L.diagonal()).sum()+2*np.log(abs(G.diagonal())).sum()+(len(x)-len(y))*np.log(TAU))
    name='segment_'+tag
    t=column(d,'bjd')
    if check:
        def direct0(V,x):
            Z=np.linalg.cholesky(V)
            a=solve_triangular(Z,np.c_[x,np.ones(len(x))],lower=True)
            z,q=a.T;v=q@q
            return -.5*(z@z-(z@q)**2/v+np.log(v)+2*np.log(np.diag(Z)).sum()+(len(x)-1)*np.log(TAU))
        rng=np.random.default_rng(776510)
        dif=[]
        for j in [0,30,100,175,200]:
            u=rng.normal(size=(len(y),4))*180.
            b=rng.normal(size=len(y))*160.
            S=j*j*np.eye(len(y))+u@u.T
            dif.append(direct0(R+H@S@H.T,x-H@b)-direct0(C+S,y-b)-off)
        assert max(abs(np.array(dif)))<1.e-6,dif
        resid=r-B@y
        corr=C/(np.diag(C)[:,None]*np.diag(C))**.5
        notes=dict(tag=tag,nseg=len(data),n=len(y),offset=off,chi=resid@resid,dof=len(x)-len(y),
               scatter=np.sqrt(resid@resid/(len(x)-len(y))),max_err=max(abs(np.array(dif))),
               med_sig=np.median(np.sqrt(np.diag(C))),max_corr=np.max(abs(corr-np.eye(len(y)))))
        n=H.sum(0)
        results=[dict(tag=tag,i=k,date=a['date'],bjd=t[k],velocity=y[k],sd=np.sqrt(C[k,k]),n=int(n[k]),
                  published=a['published'],**{'cov_%02d'%j:v for j,v in enumerate(C[k])}) for k,a in enumerate(d)]
        return notes,results
    return d,t,y,C
@lru_cache(maxsize=30)
def series(tag,law):
    d,t,y,C=compress(tag.replace('rawseg','seg'))
    state=(t-2460230.,y,np.sqrt(np.diag(C)),column(d,'BERV'),column(d,'season'),d)
    mode='offset' if law in ('main','broad','locked','astro') else law
    X=nuisance('external',mode,state)[:,1:] # template offsets already in C
    assert len(X)==len(y)
    K=C+X@X.T
    # Split off a multiple of the identity for a dense Python reference.
    v=.5*np.linalg.eigvalsh(K)[0]
    assert v>0.
    s=np.full(len(y),np.sqrt(v));A=np.linalg.cholesky(K-np.eye(len(y))*v)
    return t,y,s,np.ascontiguousarray(A)
def checks():
    stat=[];rows=[]
    for tag in ['seg90','seg21','seg78','seg97','segsoft','segfree','segbase','segcolour',
                'segblue','segred','segdrop1','segdrop2','segdrop3']:
        q,r=compress(tag,True);stat.append(q);rows.extend(r)
        print(tag,q['n'],q['nseg'],round(q['scatter'],2),round(q['med_sig'],2),q['max_err'])
        if tag=='seg90':
            a,b=r[-2:];assert [a['date'],b['date']]==['2025-12-19','2025-12-21']
            print('two days',b['velocity']-a['velocity'],np.sqrt(a['sd']**2+b['sd']**2-2*a['cov_%02d'%b['i']]))
    save('segment_reduction.csv',stat);save('segment_nights.csv',rows)
if __name__=='__main__':checks()
