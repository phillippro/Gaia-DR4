"""Compare the same image statistic across 25 secondaries. The sign uses
the direction to A at the tangent-plane reference position. At small
separation the bright core can be inside B's window and reverse this sign.
"""
from robust_summary import *
import numpy as np
from wide_profile_view import unique
def window():
    out=[];vout=[]
    sources={v['key']:v for v in read('extended/windows/sources.csv') if v['body']=='B'}
    assert len(sources)==25
    for key,s in sorted(sources.items()):
        scans=read('extended/windows/'+key+'_B_effect.csv')
        sam=[s for s in read('extended/windows/'+key+'_B_samples.csv') if s['ccd_ok']=='1']
        assert len(sam)==int(s['clear']) and len(scans)==int(s['retained'])
        assert len({v['transit'] for v in scans})==len(scans)
        for r in sam:
            n=int(r.get('length') or 12);u=float(r['unit'])
            y=np.array([float(r['s'+str(i)]) for i in range(n)])
            c=float(r['center'])
            a=c-float(r['projected'])/u
            r.update(dxB=abs(y.argmax()-c),dxA=abs(y.argmax()-a),incore=min(a,n-1.-a)>=0.)
            score=(y[-2:].sum()-y[:2].sum())/sqrt(100.+y[-2:].sum()+y[:2].sum())
            assert abs(score-float(r['asymmetry']))<1.e-7
        batch=group(sam,'transit')
        for x in scans:
            p=batch[x['transit'],]
            assert int(x['n_used'])==len(p)
            if x['complete']!='1':continue
            assert len(p)>=3
            h=median(floats(p,'asymmetry'))
            assert abs(h-float(x['med_asymmetry']))<1.e-7
            z=dict(key=key,transit=x['transit'],day=x['day'],rank=x['rank'],
                samples=len(p),asymmetry=h,abs_asym=abs(h),flag=int(abs(h)>=3),
                projected=x['shift'],along=abs(float(x['shift'])),towards=int(x['towards']),
                peak_far=sum(float(q['dxB'])>=1.5 for q in p),gmag=x['gmag'],chi=x['chi'])
            for l in ('g','m'):
                for tag in ('shift','applied','sum_gain','median_shift'):
                    e=l+'_'+tag;z[e]=x.get(e,'')
            vout.append(z)
        g=[v for v in vout if v['key']==key]
        high=[v for v in g if v['flag']]
        n=len(g)
        q=dict(key=key,sid=s['source_id'],retained=len(scans),covered=n,omitted=len(scans)-n,
               ccd_used=len(sam),peak_far=sum(r['dxB']>=1.5 for r in sam),
               A_near=sum(r['dxA']<=1.5 for r in sam),A_inside=sum(bool(r['incore']) for r in sam),
               flagged=len(high),same_sign=sum(r['towards'] for r in high),all_towards=sum(r['towards'] for r in g),
               near_A=sum(r['along']<1500. for r in g),flag_near=sum(r['along']<1500. for r in high),
               clear_majority=int(len(high)*2>n),peak_distance=median(floats(sam,'dxB')))
        join(q,g,'abs_asym along')
        for label in ('g','m'):
            w=list(map(abs,floats(g,label+'_shift')))
            if w:q['abs_'+label]=median(w);q['max_'+label]=max(w);q['valid_'+label]=len(w)
        out.append(q)
    summary('window_screen',out);summary('window_transits',vout)
    print(*(sum(q[k] for q in out)for k in ['retained','covered','ccd_used','flagged','same_sign']))
def residuals():
    sys.path.insert(0,str(D/'extended'))
    import contrast as m
    from scipy.linalg import solve_triangular
    # These are diagnostics at fixed jitter. The scientific comparisons
    # remarginalize it and reestimate all the other parameters.
    refs=unique(sum([read('results/'+tag+'_params.csv') for tag in ['paired','extended','anchor']],[]),'case model')
    out=[];sign=[]
    for name in ['hd107692','hd107692-hip-ground-smallA','hd221356','hd221356-ground-hip',
          'delorme','bcir-hip','v478-nss-hip-clockFree','hd37216-hip-ground-smallA']:
        h=m.Fit(name,0)
        s=refs[name,'0'];p=h.vector(np.full(h.dim,.5)).copy()
        p[4:6]=[float(s[k]) for k in ('sA50','sB50')]
        A,y,C=m.check.design(h,p)
        idx=np.arange(h.nGaia,h.ng);C[idx,idx]-=p[4]**2
        C[:len(h.cols),:len(h.cols)]+=h.cols@h.cols.T
        L=np.linalg.cholesky(C)
        W=solve_triangular(L,np.eye(len(y)),lower=True)
        V=W@A;Q=np.linalg.qr(V,mode='reduced')[0]
        R=(W-Q@(Q.T@W));r=R@y
        K=R.T@R;z=r@r;v=R.T@r
        assert abs(h.direct(p)[1][0]-z)<2.e-6
        T=m.table(h.key);columns={'g_shift':np.zeros(len(y)),'m_shift':np.zeros(len(y)),
            'g_applied':np.zeros(len(y)),'W':np.zeros(len(y))}
        flags=np.zeros(len(y),bool);sel=np.zeros(len(y),bool)
        case=[]
        for i,q in enumerate(h.attrs):
            if q['body']=='A':continue
            e=T[q['transit_id']]
            d=K[i,i];dev=v[i]/sqrt(d)
            t=dict(case=name,index=i,key=h.key,transit=q['transit_id'],day=e['day'],student=dev,
                resid_mas=v[i]/d,sigma_pred=1./sqrt(d),shift=e['shift'],graded=e['complete'],rank=e.get('rank',''))
            if e['complete']=='1':
                sel[i]=True
                flags[i]=float(e['abs_asym'])>=3.
                t.update(asymmetry=e['med_asymmetry'],flag=int(flags[i]))
                for key,a in columns.items():
                    a[i]=-.5*float(e['med_asymmetry']) if key=='W' else float(e[key])
                    t[key]=a[i]
            case.append(t)
        for j,q in enumerate(sorted(case,key=lambda u:-abs(u['student']))):q['resid_rank']=j+1
        out+=case
        for k,X in columns.items():
            for part,keep in [('all',sel),('flag_only',flags),('else',sel&~flags)]:
                if not np.any(keep):continue
                F=X*keep;X1=R@F;g=X1@X1;mu=-(X1@r)/g
                test=r+mu*X1
                assert abs((z-test@test)-mu*mu*g)<1.e-6
                sign.append(dict(key=h.key,case=name,kind=k,part=part,n=int(np.sum(keep)),sA=p[4],sB=p[5],
                    slope=mu,sigma=1./sqrt(g),gain=mu*mu*g,chi0=z,fixed_gain=-(2.*r@X1+g),
                    posterior=mu*g/(1+g),posterior_sigma=1./sqrt(1+g),logBF=.5*((mu*g)**2/(1+g)-np.log1p(g))))
    summary('window_residuals',out);summary('window_response',sign)
    for q in sign:
        if q['kind']=='g_shift' and q['part']=='all':print(q['case'],*(round(q[k],3) for k in 'slope sigma gain fixed_gain'.split()))
if __name__=='__main__':window();residuals()
