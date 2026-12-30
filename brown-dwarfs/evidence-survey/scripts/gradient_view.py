"""Audit the contrast-limited velocity sets and the two withheld wavelength halves."""
from strip_patterns_view import *
F0=D/'gradient'
CH={'three':[0,7,2],'four':[0,7,2,4],'all':[1,2,3,4,5,6,7],
    'noWidth':[1,2,3,4,5,7],'kinematic':[0,7]}
def table(x,k):return np.array([n(r,k)for r in x])
@lru_cache(None)
def slopes(source):
    d=F0/source
    ref=input_checks(d,8);t,w=loadwaves(d)
    assert len(t)==48
    # The input amplitudes scale with wavelength, using the same
    # four strips and actual times. Check each half-circle moment.
    wl={r['h']:n(r,'wl')for r in rd(S/'spectral/basis_manifest.csv')}
    u=fromfiles(G if source=='emp'else D/'strips'/source,'input')
    p=by(u,'tag h')
    for a in ref:
        x=(wl[a['h']]-1630.)/150.
        assert abs(x)<1.
        q,=p[a['tag'],a['h']]
        for col in ('gray','thermal'):eq(n(a,col),n(q,col)*x)
        for col in ('max_gray','max_thermal','flux_rms'):eq(n(a,col),n(q,col)*abs(x))
    return w
@lru_cache(None)
def terms(source,mask,subset):
    h,y,C,J,u,A,B=at(source,mask,subset)
    w=slopes(source)
    G=np.stack([h@w[mask,'gray'+str(i)]/GRAY for i in range(4)]).T
    H=np.stack([h@w[mask,'thermal'+str(i)]/HOT for i in range(4)]).T
    return y,C,J,u,A,B,G,H
def discrepancy(d,C,idx):
    s=C[idx][:,idx]
    return d[idx]@np.linalg.solve(s,d[idx])
def verify(a,mask,subset,initial=True,trial=None):
    y,C,J,u,A,B,G,H=terms(a['source'],mask,subset)
    g,t,x,z=(coeff(a,k)for k in 'gtuv')
    cap=n(a,'pmax');k=n(a,'velocity');r=n(a,'gradient')
    first=lambda a,b:max(abs(a)+abs(b))
    actual=cap*max(first(g+x,t+z),first(g-x,t-z))
    eq(actual,n(a,'actual'));eq(cap*first(x,z),n(a,'trend'))
    if r>0.:
        expected=cap*max(first(g+x/r,t+z/r),first(g-x/r,t-z/r))
    else:
        expected=cap*first(g,t)
        assert first(x,z)<1.e-7
    eq(expected,n(a,'endpoint'))
    w=u*k+A@g+B@t+G@x+H@z
    d=y-w
    idx=CH[a['channels']]
    loss=discrepancy(d,C,idx)
    if initial:
        q=vec(a,['diff_'+j for j in KEYS])
        assert max(abs(q-d))<1.e-5*(1.+max(abs(q)))
        if 'loss'in a:
            eq(loss,n(a,'loss'))
            assert expected<=n(a,'cap')+1.e-6
            # Independent certificate using the support function of
            # the admissible bounded box in the direction of the residual.
            E=np.vstack((A.T+B.T,A.T-B.T))*.5
            S0=np.vstack((G.T+H.T,G.T-H.T))*.5
            W=.5*np.r_[E-r*S0,E+r*S0]
            v=np.linalg.solve(C[idx][:,idx],d[idx])
            support=n(a,'cap')/cap*sum(abs(W[:,idx]@v))
            val=(w-u*k)[idx]@v
            assert abs(support-val)<.00005*(1.+loss),(support,val,a)
            if trial is not None:eq(loss,n(trial,a['model']))
        else:
            assert max(abs(d[idx]))<1.e-5*(1.+n(a,'endpoint'))
            assert n(a,'dual')<1.e-4*(1.+expected)
    return y,C,J,w,loss
def process(source,check,partial):
    home=F0/source;z=rd(home/'amplitude.csv');q=rd(home/'central.csv');f0=rd(home/'predictions.csv')
    assert len(z)==297 and len(f0)==450
    key='mask subset channels gradient'
    unique(z,key+' cap');unique(q,key+' model');unique(f0,key+' cap model')
    dic=by(z,key+' cap')
    for r in z:
        assert r['source']==source and n(r,'err')<1.e-5*(1.+n(r,'minimum'))
        crit=n(r,'critical')
        assert n(r,'minimum')<=min(n(r,k)for k in ('zero','rigid','published'))+.00001
        if r['lower']:
            assert n(r,'lower')<=n(r,'best')<=n(r,'upper') and n(r,'minimum')<=crit+.0001
            for label,target in [('zero',0.),('rigid',221.8105763704646),('published',VEL)]:
                assert (n(r,'lower')<target<n(r,'upper'))==(n(r,label)<crit) or abs(n(r,label)-crit)<.0001
        else:assert n(r,'minimum')>crit-.0001
    for key0,rows in grouped(z,key):
        r=sorted(rows,key=lambda a:n(a,'cap'))
        for k in ['minimum','zero','published','rigid']:
            assert max(np.diff(table(r,k)))<.0001
        rr=[v for v in r if v['lower']]
        if len(rr)>1:
            assert max(np.diff(table(rr,'lower')))<.01 and min(np.diff(table(rr,'upper')))>-.01
    for a in q:verify(a,a['mask'],a['subset'])
    for a in f0:
        k=tuple(a[c]for c in (key+' cap').split())
        verify(a,a['mask'],a['subset'],trial=dic[k][0])
    check['sets']+=z;check['exact']+=q
    if partial and source!='emp':return
    dest=F0/'confirm'/source
    trace=rd(dest/'selected.csv');sel={r['name']:r for r in trace}
    assert len(sel)==len(trace)==(16 if source=='emp'else 4)
    check['maps']+=trace
    ss=input_checks(dest,len(sel));xx,W=loadwaves(dest)
    assert len(xx)==len(sel)*6
    names=by(ss,'name')
    for a in trace:
        verify(a,a['mask'],a['subset'])
        tr=names[a['name'],]
        assert len(tr)==30
        wl={r['h']:n(r,'wl')for r in rd(S/'spectral/basis_manifest.csv')}
        for r in tr:
            v=(wl[r['h']]-1630.)/150.
            assert r['source']==a['source']
            i=coeff(a,'g')+v*coeff(a,'u');j=coeff(a,'t')+v*coeff(a,'v')
            assert n(r,'max_gray')<=max(abs(i))*n(a,'pmax')+.00001
            assert n(r,'max_thermal')<=max(abs(j))*n(a,'pmax')+.00001
            eq(n(r,'shift'),n(a,'velocity')*n(r,'sign'))
    for r in xx:
        m=r['mask'];name=r['name'];a=sel[name]
        p=a['mask']
        role='fit'if p==m else ('hold' if {m,p}=={'blue','red'}else'other')
        y,C,J,w,loss=verify(a,m,'full',False)
        got=vec(r);d=y-got
        L=discrepancy(d,C,CH['all'])
        hc=discrepancy(d,J,CH['all'])
        lab=dict(source=source,name=name,training=p,test=m,role=role,model=a['model'],
                 gradient=a['gradient'],cap=a['cap'],actual=a['actual'],trend=a['trend'],linear=loss,
                 loss=L,robust=hc,critical=a['critical'],compatible=int(L<n(a,'critical')))
        for i,key in enumerate(KEYS):
            lab.update({key:got[i],key+'_obs':y[i],key+'_sd':np.sqrt(C[i,i]),key+'_linear':w[i],
                         key+'_bend':n(r,key+'_center')-y[i],key+'_res':d[i]})
        check['replay'].append(lab)
        if m=='full'and p=='full'and source=='emp':
            h=baseline('full')
            for sub in ['no_low']+['drop%d'%i for i in range(22)]:
                b0,q0,C0,J0=project(h[2],h[1],sub)
                z0=b0@W[m,name]
                check['dates'].append(dict(source=source,name=name,subset=sub,gradient=a['gradient'],cap=a['cap'],model=a['model'],
                    **dict(zip(KEYS,q0-z0)),loss=discrepancy(q0-z0,C0,CH['all'])))
def run(partial=False):
    data=defaultdict(list)
    for k in SOURCES:
        process(k,data,partial)
        print('verified',k,flush=True)
    for k,rows in data.items():output('cd_gradient_'+k,rows)
if __name__=='__main__':run('--part'in sys.argv)

