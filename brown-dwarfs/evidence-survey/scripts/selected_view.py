"""Check spatial assignments after selecting a time of greatest B dimming.

At fixed proposal times the simultaneous measurements can be compared
to a vector sign null. At the top of a period search they have a very
different distribution. Compare to the same search in each realization.
"""
from reopen_view import *
def enrich(r):
    corr=n(r,'corr');fac=np.sqrt(1.-corr*corr)
    a=n(r,'onlyB_sd')/fac;b=n(r,'onlyN_sd')/fac
    y=n(r,'B_common');z=n(r,'N_common')
    u=y/a;v=z/b
    check_equal(u-corr*v,n(r,'onlyB_z')*fac)
    check_equal(v-corr*u,n(r,'onlyN_z')*fac)
    check_equal(y+z,n(r,'total_flux'))
    check_equal(a*a+b*b+2.*a*b*corr,n(r,'total_sd')**2)
    chi=n(r,'chi2')
    for s1,s2 in [(u,n(r,'onlyN_z')),(v,n(r,'onlyB_z')),(n(r,'trade_z'),n(r,'total_z'))]:
        check_equal(s1*s1+s2*s2,chi)
    for k in 'B N A C D small both curve'.split():
        check_equal(n(r,k+'_loss'),n(r,k+'_z')*n(r,k+'_error'))
    # Improvement in chi square for the best unconstrained B-only
    # loss vs an equal-and-opposite detector exchange alone. A second
    # statistic restricts B, N to losses. No joint detection claim.
    dt=u*u-n(r,'trade_z')**2
    return dict(r,Bstd=u,Nstd=v,B_over_trade=dt,
                B_over_N=max(0.,u)**2-max(0.,v)**2,
                trade_fraction=n(r,'trade_z')**2/max(1.e-12,chi),
                B_retained=(y+z)/y if abs(y)>1.e-12 else np.nan)
def main():
    v=rows('selectedFull/channels_*.csv',16)
    assert len(v)==6149
    check(v,'test',2.e-5);unique(v,'group selection scheme rep draw')
    obs={r['selection']:enrich(r)for r in v if r['group']=='data'}
    assert len(obs)==5
    a,b=obs['B'],obs['small']
    assert n(b,'P')==P14 and n(b,'epoch')==E14
    for k in b:
        if k not in ('selection','test'):assert b[k]==obs['curve'][k]
    dirs=by(rows('reBlindNull/null_*.csv',128),'scheme rep draw')
    all_=[enrich(r)for r in v if r['group']!='data']
    measures=[]
    for l,g in grouped(all_,'group scheme'):
        win=l['group']=='winner'
        old=b if l['group']=='fixed14'else a
        assert len(g)==1024
        for r in g:
            t,=dirs[r['scheme'],r['rep'],r['draw']]
            s=t if win else old
            for k in ('epoch','duration','P'):check_equal(r[k],s[k])
            if win:check_equal(r['B_z'],t['normal'])
            else:
                if old is b:check_equal(r['B_z'],t['test'])
                for k in 'samples B_error N_error total_sd trade_sd corr'.split():check_equal(r[k],old[k])
        batches=[('all',g)]
        if win:
            # Local subsets are descriptive consistency checks.
            batches+= [('higher',[r for r in g if n(r,'B_z')>=n(old,'B_z')]),
                    ('near',sorted(g,key=lambda r:abs(n(r,'B_z')-n(old,'B_z')))[:256]),
                    ('support',sorted(g,key=lambda r:abs(np.log(n(r,'B_error')/n(old,'B_error'))))[:256])]
        for label,z in batches:
            if not z:continue
            for k in ('B_z N_z A_z C_z D_z small_z both_z curve_z corr total_z trade_z onlyB_z onlyN_z '
                      'Bstd Nstd B_over_trade B_over_N trade_fraction B_retained chi2 total_flux B_common N_common').split():
                if not win and k=='B_retained':continue
                u=np.array([n(r,k) for r in z]);assert np.isfinite(u).all()
                val=n(old,k);N=len(z);hi=sum(u>=val);lo=sum(u<=val)
                measures.append(dict(**l,subset=label,metric=k,observed=val,N=N,higher=hi,lower=lo,
                        upper=(1.+hi)/(1.+N),lower_p=(1.+lo)/(1.+N),mean=np.mean(u),sd=np.std(u,ddof=1),
                        **dict(zip(('q05','q16','q50','q84','q95'),np.quantile(u,[.05,.16,.5,.84,.95])))))
    output('selected_channels',list(obs.values()));output('selected_conditional',measures)
    print(len(all_),len(measures),'maximum replay difference',max(n(r,'test')for r in v))
if __name__=='__main__':main()
