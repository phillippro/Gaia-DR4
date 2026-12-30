"""Numerical audit of the high dimensional CD-35 B surface projections.

These are diagnostics at the published clock. The reference spectral
line profile, the velocity waveform and the comparison observations
overlap. Never combine their probabilities with discovery evidence.
"""
from ground_view import *
from scipy.stats import t as Td, f as Fd
D=S/'spectral/profiles/surface'
LABELS='emp hard soft vs8 vs11 limb0 limb9 tight external offset'.split()
A='label cal mask'
B='shape group kind'
def f(d,k):return np.array([float(x[k])for x in d])
def eq(a,b,tol=2.e-6):
    assert abs(a-b)<tol*(1.+abs(b)),(a,b)
def allrows(folder,name,omit=True):
    z=[]
    for lab in LABELS:
        for pattern in (['basic','omit']if omit and lab in ['emp','external']else ['basic']):
            d=rd(D/folder/f'{name}_{lab}_{pattern}.csv')
            for r in d:
                assert r['label']==lab
                assert (len(r['mask'].split())==1)==(pattern=='omit')
                if pattern=='omit':assert r['cal']=='0.55'
            z.extend(d)
    check(z,'identity',1.e-4)
    return z
def checks():
    rows=[]
    for k in LABELS:
        for v in sorted((D/k).glob('check_*.csv')):
            a,=rd(v);assert a['label']==k;rows.append(a)
            eq(sum(n(a,'mom'+str(i))for i in range(4)),n(a,'moment'))
            eq(sum(n(a,'weight'+str(i))for i in range(4)),.5)
            b=n(a,'limb')
            # The first moment of the absolute projected rotation speed.
            eq(n(a,'moment'),n(a,'vsini')*(4.*(1.-b)/(3.*pi)+b/4.)/(1.-b/3.))
            assert n(a,'min_signal')>0.
    unique(rows,'label h')
    assert len(rows)==149
    for key,tol in zip('transfer moment_err score_error max_rv_step covariance_error'.split(),
                      [.001,1.e-6,5.e-6,.2,5.e-7]):check(rows,key,tol)
    for k,r in grouped(rows,'label'):
        assert sum(int(q['pixels'])for q in r)==(453896 if k['label']=='tight'else 562376)
    output('cd_strip_checks',rows)
def projected():
    folder='summaries'
    Z=A+' selection clock '
    form=allrows(folder,'fit')
    response=allrows(folder,'response')
    unique(form,Z+B+' jitter')
    check(form,'check',1.e-5);unique(response,Z+'parameter')
    for v in form:
        eq(n(v,'speed'),(n(v,'K')/n(v,'sd'))**2)
        eq(n(v,'gain'),n(v,'rigid')-n(v,'joint'))
    lim=allrows(folder,'bound',False)
    for v in lim:
        assert max(n(v,'joint_peak'),n(v,'solo_peak'))<n(v,'limit')+1.e-7
        assert n(v,'speed')>-1.e-6
    inj=allrows(folder,'inject',False);unique(inj,Z+B+' jitter trial')
    prior=allrows(folder,'prior')
    check(prior,'check_log',1.e-6)
    output('cd_strip_projection',[r for r in form if r['mask']=='' and r['cal']=='0.55' and r['jitter']=='0.0'
                and r['selection']in ('full','no_low')and r['clock']=='one'and r['shape']in ('width','both')])
    output('cd_strip_bound',[r for r in lim if r['mask']=='' and r['cal']=='0.55' and r['kind']=='bands' and r['selection']=='full'])
    output('cd_strip_linear',[r for r in inj if r['mask']=='' and r['cal']=='0.55' and r['selection']=='full'])
    return form,response
def compare(form,response):
    Z=A+' window '
    nit,vals,fit,lim=[allrows('scatter',k)for k in ['night_test','night_values','fit','limit']]
    unique(nit,Z+'kind');unique(vals,A+' time');unique(fit,Z+B+' estimator')
    unique(lim,Z+B+' estimator limit')
    assert len(vals)==22*80
    for r in lim:
        assert all(abs(n(r,k))<=n(r,'limit')+1.e-7 for k in ('b0','b1','b2','b3'))
        assert n(r,'penalized')>-1.e-6
    direct=by([r for r in nit if r['window']=='full'],A+' kind')
    series=by([r for r in response if r['selection']=='full'and r['clock']=='one'],A+' parameter')
    trans=by([r for r in form if r['selection']=='full'and r['clock']=='one'and r['jitter']=='0.0'],A+' '+B)
    base='velocity even odd gray0 gray1 gray2 gray3 thermal0 thermal1 thermal2 thermal3'.split()
    for labels,xx in grouped(vals,A):
        key=tuple(labels.values());assert len(xx)==22
        g=f(xx,'clock');g-=g.mean();h=g/(g@g)
        assert np.max(abs(h-f(xx,'projection')))<1.e-8
        for c in ['rigid']+base:
            y=f(xx,c);z=h@y
            if c in base:eq(z,n(series[key+(c,)][0],'value'))
            if c in ('rigid','velocity'):
                r=direct[key+(('rigid'if c=='rigid'else'unrestricted'),)][0]
                u=1. if c=='rigid'else 1000.
                eq(z*u,n(r,'mu'))
                eq(u*np.std(y-z*g,ddof=2)/np.linalg.norm(g),n(r,'err'))
        eq(n(direct[key+('rigid',)][0],'mu'),n(trans[key+('width','none','none')][0],'raw'))
    sample=[]
    for r in fit:
        if r['estimator']=='formal':
            k=tuple(r[t]for t in (A+' '+B).split())
            q=trans[k][0]
            for a in ['K','sd','alone','joint','rigid']:eq(n(r,a),n(q,a))
        if r['estimator']!='sample':continue
        sample.append(r)
    check(sample,'check',1.e-5);check(sample,'intercept',1.e-5)
    # Compare two independent forms of the Student statistic.
    for r in sample:
        p=n(r,'speed')*n(r,'df')/(n(r,'resid_df')+n(r,'joint'))
        eq(p,(n(r,'K')/n(r,'K_se'))**2)
    for v in [r for r in sample if r['window']=='full'and r['mask']==''and r['cal']=='0.55']:
        eq(2.*Td.sf(abs(n(v,'K')/n(v,'K_se')),n(v,'df')),n(v,'p_speed'))
        m=n(v,'dim')-1;df=n(v,'df')+1.
        eq(Fd.sf(n(v,'joint')*df/(m*n(v,'resid_df')),m,df),n(v,'p_joint'))
    output('cd_strip_nightly',nit)
    output('cd_strip_series',[r for r in vals if not r['mask'] and r['cal']=='0.55'])
    output('cd_strip_scatter',[r for r in fit if r['window']=='full'and r['mask']=='' and r['cal']=='0.55'])
    output('cd_strip_scatter_bound',[r for r in lim if r['window']=='full' and r['cal']=='0.55'and r['mask']=='' and r['estimator']=='sample'])
    output('cd_strip_sensitivity',[r for r in sample if r['kind']in('none','step','bands')and r['shape']=='width'])
if __name__=='__main__':
    checks();compare(*projected())
