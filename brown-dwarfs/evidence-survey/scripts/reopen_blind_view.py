"""Search on all quality-zero J1316 measurements without a timing mask.

Compare the highest ranked feature in each new extraction with the
two selected clocks. The rank is separate from the formal box depth.
"""
from reopen_view import *
import sys
SEARCH='case site method selection'
def maximum():
    clean=rows('reBlind/clean_*.csv',18)
    peaks=rows('reBlind/peaks_*.csv',18)
    sect=rows('reBlind/sections_*.csv',18)
    fixed=rows('reBlind/fixed_*.csv',18)
    unique(fixed,SEARCH+' shape cycle')
    unique(peaks,SEARCH+' sign rank')
    unique(sect,SEARCH+' sign rank sector')
    # The cleanup metadata are per sector and multiple selections
    # reuse each sector. Verify repeated values agree exactly.
    for name,g in grouped(clean,'case site method sector'):
        assert all(v==g[0]for v in g)
    check(peaks,'error',2.e-6)
    sections=by(sect,SEARCH+' sign rank')
    clock=by(fixed,SEARCH+' shape')
    vals=by(peaks,SEARCH+' sign')
    assert len(vals)==36 and len(clock)==36
    best={k:next(r for r in v if r['rank']=='1')for k,v in vals.items()}
    b=best['every','B','main','all','1']
    p=n(b,'P')
    out=[]
    for k,g in vals.items():
        h=best[k]
        assert 1<=len(g)<=20
        f0=1./n(h,'P')
        for j,r in enumerate(g):
            assert int(r['rank'])==j+1 and int(r['sign'])in (-1,1)
            check_equal(n(r,'normal')*n(r,'sd'),r['score'])
            if j>0:assert n(r,'normal')<=n(g[j-1],'normal')
            if j>=6:continue
            q=sections[k+(r['rank'],)]
            assert len(q)==int(r['nsec'])
            for a,c in [('part',1.),('support',n(r,'support')),('inside',n(r,'npts'))]:
                check_equal(sum(n(u,a)for u in q),c)
            check_equal(max(n(u,'part')for u in q),r['peak_sec'])
            check_equal(sum(n(u,'depth')*n(u,'support')for u in q)/n(r,'support'),r['depth'])
        z={**h,'shift14':abs(f0-1./P14),'shift_new':abs(f0-1./p)}
        for t in ['bins','exact']:
            u=clock[k[:-1]+(t,)]
            assert len(u)==n(u[0],'total')
            for l in ('depth','unc','z','total'):
                assert len(set(r[l] for r in u))==1
                z[t+'_'+l]=u[0][l]
            check_equal(n(u[0],'z')*n(u[0],'unc'),u[0]['depth'])
            w=sum(n(r,'support')for r in u)
            d=sum(n(r,'loss')*n(r,'support')for r in u)
            assert 0<w
            # The background-flux profile is removed in the simultaneous
            # fit. Recover the common depth including that correction.
            sw=sum(n(r,'active')for r in u)
            H=n(h,'nh') # weights have unit mean
            den=w-sw*sw/H
            check_equal(float(z[t+'_depth']),d/den)
            check_equal(float(z[t+'_unc']),n(h,'sd')/np.sqrt(den))
        out.append(z)
    output('reopened_search',out);output('reopened_peak_sector',sect)
    output('reopened_search_all',peaks);output('reopened_fixed',fixed)
    output('reopened_clean',[g[0] for lab,g in grouped(clean,'case site method sector')])
    print('Maximum',p,b['epoch'],b['duration'],b['normal'],b['bank'])
def calibration():
    bench=by(rd(S/'results/reopened_search.csv'),SEARCH+' sign')
    data=rows('reBlindNull/null_*.csv',128)
    unique(data,SEARCH+' scheme rep draw')
    d=[]
    assert len(data)==2048
    check(data,'error',1.e-6)
    for lab,g in grouped(data,SEARCH+' scheme'):
        ref=tuple(lab[k]for k in SEARCH.split())
        a,=bench[ref+('1',)]
        c,=bench[ref+('-1',)]
        assert len({r['seed']for r in g})==64 and len(g)==1024
        assert len(set(r['fixed'] for r in g))==1
        check_equal(g[0]['fixed'],a['bins_z'])
        for v in g:
            assert n(v,'bank')==n(a,'bank')and n(v,'nh')==n(a,'nh')
            check_equal(n(v,'score')/n(v,'sd'),v['normal'])
        for label,main,key,z in [('max',a,'normal',n(a,'normal')),('rise',c,'normal',n(c,'normal')),
                      ('test14',a,'test',n(a,'bins_z')),('grid14',a,'normal',n(a,'bins_z'))]:
            y=np.array([n(r,key)for r in g]);cnt=len(y)
            seen=int(sum(y>=z))
            # Wilson interval for the Monte Carlo hit probability,
            # conditional on this surrogate procedure.
            q=seen/cnt;h=1.95996398454
            mid=(q+h*h*.5/cnt)/(1.+h*h/cnt)
            e=h*np.sqrt(q*(1.-q)/cnt+.25*h*h/cnt**2)/(1.+h*h/cnt)
            d.append(dict(**lab,stat=label,period=n(main,'P')if '14'not in label else P14,observed=z,N=cnt,
                         hits=seen,p=(1.+seen)/(1.+cnt),lo=mid-e,hi=mid+e,random_sd=np.std(y),
                         q50=np.median(y),q90=np.quantile(y,.90),q95=np.quantile(y,.95),q99=np.quantile(y,.99)))
    output('reopened_null',d)
if __name__=='__main__':
    f=dict(maximum=maximum,calibration=calibration)
    for name in sys.argv[1:] or f:f[name]()
