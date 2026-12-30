"""Independent reconstruction of measured gains, likelihoods and population summaries.
Run from the extracted folder, including its input/ and results/ subdirectories.
"""
from positions import *
from counts import upper, keysets
from population import posterior,combine
from scipy.integrate import quad
from scipy.special import logsumexp
import hashlib
def plain_motion(a,q):
    # Scalar elliptic root and rotated Thiele-Innes coefficients.
    P=100.*3.**q[0];e=.8*q[2];ci=2.*q[3]-1
    O=math.pi*q[4];w=T*q[5]
    C,S=math.cos(O),math.sin(O)
    c,s=math.cos(w),math.sin(w)
    A=C*c-S*s*ci;B=S*c+C*s*ci;F=-C*s-S*c*ci;G=-S*s+C*c*ci
    sid=a.pi*((P/365.25)**2*a.mb/J)**(1./3.)
    curve=[]
    for t,u,v in zip(a.t,a.u,a.v):
        M=math.remainder(T*(t/P+q[1]),T)
        E=brentq(lambda z:z-e*math.sin(z)-M,-4.2,4.2,xtol=1.e-14)
        x=math.cos(E)-e;y=math.sqrt(1-e*e)*math.sin(E)
        curve.append(sid*(u*(A*x+F*y)+v*(B*x+G*y)))
    return np.array(curve)
def brute(a,signal):
    # Marginalize the linear model by a second QR decomposition at
    # every jitter node directly in the space of individual positions.
    h,w=roots_legendre(112)
    phi=(h+1)*.5*math.asinh(20./.05)
    logs=[]
    Y=np.column_stack([a.y,a.y-signal,a.y+signal])
    for t,v in zip(phi,w):
        j=.05*math.sinh(t)
        sd=np.sqrt(a.s**2+.04+j*j)
        Q,R=np.linalg.qr(a.x/sd[:,None])
        B=Y/sd[:,None]
        chi=np.sum((B-Q@(Q.T@B))**2,axis=0)
        logs.append(-.5*chi-np.log(sd).sum()-np.log(abs(np.diag(R))).sum()+math.log(v*math.cosh(t)/(1.+j*j)))
    z=logsumexp(np.stack(logs),axis=0)
    return np.logaddexp(z[1],z[2])-math.log(2)-z[0]
def test():
    q=read(I/'sample.csv');refs=[r for r in q if r['reference']=='1']
    assert len(refs)==len(META)==22 and len(Z)==1739
    assert len({v[c]for v in q for c in ('A_id','B_id')})==2*len(q)==118
    for r in q:
        assert bool(int(r['reference']))==(.08*J<=float(r['MA']) and 15<=float(r['MB'])<=75
             and r['status']==('standard'if r['group']=='cold'else 'reference'))
    d=read(O/'replay.csv');z=read(O/'target_evidence.csv')
    qrerr=0.;numerr=0.;powererr=0.;abs_err=0.
    for k in sorted(META):
        a=Track(k);r=a.replay();t=one(d,key=k)
        assert not r['pass_B'] and abs(r['score']-float(t['score']))<1.e-6
        powererr=max(powererr,r['delta'])
        U=np.random.default_rng(701+len(k)).random((3,7))
        U[0,2]=0.;U[1,2]=.999
        trial=a.motion(U)
        for j,q in enumerate(U):
            alt=plain_motion(a,q)
            abs_err=max(abs_err,max(abs(alt-trial[j])))
            signal=.05*2**q[6]*alt
            L=brute(a,signal)
            def recon(n):return next(a.ratios(signal[None,:],{'one':1.},n=n))[1][0]
            qrerr=max(qrerr,abs(L-recon(112)))
            numerr=max(numerr,abs(L-recon(a.nodes)))
    print('22 grids, largest peak discrepancy',powererr)
    print('66 scalar orbits, largest deviation in mas',abs_err)
    print('Worst log BF discrepancy, QR and quadrature',qrerr,numerr,flush=True)
    assert max(qrerr,abs_err)<1.e-6 and numerr<.001
    # Direct integral on [0,1] is independent of the Bernstein expansion.
    data=read(O/'population.csv')
    profiles=read(I/'double_track.csv')
    probs=[]
    for r in data:
        if r['prior']!='uniform' or r['sample']!='ref22':continue
        b={v['key']:float(v['BF'])for v in z if v['method']==(r['method'] if r['kind']=='gaia_B'else 'nominal')
           and v['law']==r['law']and v['low']==r['low']}
        assert set(b)==set(META)
        if r['kind']=='one_fit_per_system':
            p=float(r['method'].split('_')[1])
            b.update({v['key']:combine(v,p) for v in profiles if v['law']==r['law']})
        if r['kind']=='survey_broad':
            p=float(r['method'].split('_')[1])
            b={k:combine(v,p)for k,v in META.items()}
        assert len(b)==22
        lik=lambda x:math.prod(1.+x*(q-1.)for q in b.values())
        norm=quad(lik,0,1)[0]
        probs.append(abs(quad(lik,0.,float(r['upper95']))[0]/norm-.95))
        assert abs(norm-float(r['integrated_vs_empty']))<1.e-9
    print('Posterior integral checks',len(probs),max(probs))
    assert max(probs)<1.e-9
    assert abs(posterior([1.]*22)['upper95']-.95)<1.e-12
    assert abs(posterior([1.e-15]*22)['upper95']-(1.-.05**(1./23)))<1.e-10
    r=read(O/'matched_draws.csv'); checks=read(O/'matched_limits.csv')
    for law in set(x['law'] for x in r):
        t=one(checks,law=law)
        p=[int(x['above'])/int(x['n'])for x in r if x['law']==law]
        assert len(p)==22 and abs(sum(p)-float(t['expected']))<1.e-10
        if t['upper95']:assert abs(math.prod(1.-float(t['upper95'])*e for e in p)-.05)<1.e-9
        else:assert math.prod(1.-x for x in p)>.05
    for k in META:
        a=float(one(r,key=k,law='q10')['efficiency'])
        b=float(one(read(O/'detection_by_target.csv'),key=k,mode='solo',q=.1)['fraction'])
        assert abs(a-b)<.06
    print('Independent injections checked for all targets')
    assert abs(float(one(read(O/'robust.csv'),method='control')['upper95'])-
         float(one(data,method='nominal',sample='ref22',law='q05to10',prior='uniform')['upper95']))<1.e-8
    # Benchmark injections pair the same Gaussian vectors and phases
    # with fixed periods. A simulated empty target must match bit for bit.
    extra=read(O/'benchmark_injections.csv')
    dbench=read(O/'benchmark_draws.csv')
    assert len(extra)==44 and len(dbench)==22*3*4
    for k in META:
        assert one(extra,key=k,law='null')['above']==one(r,key=k,law='null')['above']
    for row in read(O/'benchmark_limits.csv'):
        sel=[z for z in extra if z['law']==row['law']]
        assert len(sel)==22 and all(float(z['low'])==float(z['high'])==277.59 for z in sel)
        power=[int(z['above'])/int(z['n']) for z in sel]
        assert abs(sum(power)-float(row['expected']))<1.e-12
        assert abs(math.prod(1.-x for x in power)-float(row['all_miss']))<1.e-12
    from scipy.stats import beta
    for ref,rows in ((checks,r),(read(O/'benchmark_limits.csv'),extra)):
        for row in ref:
            sel=[z for z in rows if z['law']==row['law']]
            bound=[beta.ppf(.005/22,int(z['above']),1+int(z['n'])-int(z['above']))if int(z['above']) else 0. for z in sel]
            assert abs(sum(bound)-float(row['lower_sum']))<1.e-9
            if row['upper95_mc']:
                assert abs(math.prod(1.-float(row['upper95_mc'])*x for x in bound)-.045)<1.e-10
            else:assert math.prod(1.-x for x in bound)>.045
    for row in read(O/'benchmark.csv'):
        means=[sum(float(z['BF']) for z in dbench if z['law']==row['law'] and z['key']==k)/4. for k in META]
        prob=lambda x:math.prod(1.+x*(j-1.) for j in means)
        assert abs(quad(prob,0.,float(row['upper95']))[0]/quad(prob,0.,1.)[0]-.95)<1.e-9
    # Independent dense trapezoidal integration over the hypothetical
    # parent fraction, including conditional selection normalization.
    v=np.linspace(0,1,10001)
    for row in read(O/'selection.csv'):
        b=[float(t['BF'])for t in z if t['method']=='nominal'and t['low']=='100'and t['law']==row['law']]
        ratio=float(row['inclusion_ratio'])
        y=np.ones_like(v)
        for j in b:y*=(1.-v+ratio*j*v)/(1.-v+ratio*v)
        cdf=np.r_[0.,np.cumsum(y[1:]+y[:-1])]
        assert abs(np.interp(.95*cdf[-1],cdf,v)-float(row['upper95_parent']))<1.e-6
    hd=read(I/'hd206893.csv')
    for case,p,val in [('replacement','277.59',1.46),('replacement','600.0',.80),('night','600.0',1.27)]:
        assert abs(float(one(hd,case=case,period=p)['upper'])-val)<.005
    print('Benchmark, selection, count uncertainty and HD 206893 endpoints verified')
    designs=read(I/'forecast.csv')
    for row in read(O/'forecast.csv'):
        sky=[v for v in designs if v['sigma']==row['microarcsec'] and int(v['min_valid'])>=500]
        assert len(sky)==13 and len({v['hd'] for v in sky})==13
        assert all(v['period']=='277.59' and v['mass']=='0.4' for v in sky)
        h=row['threshold'];good='right14' if h=='passes14' else 'right'
        c=np.array([float(v[good])for v in sky])
        d=np.array([float(v[h])for v in sky])
        assert abs(-np.expm1(np.log1p(-.1*c).sum())-float(row['chance_correct_at_f10']))<1.e-9
        if row['zero_flag_upper95']:
            assert abs(np.log1p(-d*float(row['zero_flag_upper95'])).sum()-math.log(.05))<1.e-9
        else:assert np.prod(1.-d)>.05
    for row in read(O/'survey_size.csv'):
        p=1.-float(row['efficiency'])*float(row['goal_fraction'])
        assert int(row['targets'])==next(i for i in range(1,10000) if p**i<=.05)
    print('Imaging design and survey sizes checked')
    if '--parent'in sys.argv:
        for v in read(I/'provenance.csv'):
            assert hashlib.sha256((D.parent/v['file']).read_bytes()).hexdigest()==v['sha256']
        print('Parent source digests verified')
    if (D/'MANIFEST.sha256').is_file():
        lines=(D/'MANIFEST.sha256').read_text().splitlines()
        for line in lines:
            sig,name=line.split('  ',1)
            assert D in (D/name).resolve().parents and hashlib.sha256((D/name).read_bytes()).hexdigest()==sig,name
        print(len(lines),'archive files verified')
    print('Verified')
if __name__=='__main__':test()
