"""Rebuild public Lick bins and six conditional sensitivity bounds."""
from study import *
from rv_limits import veclimit,AU

def run():
    src=ROOT/'raw/lick_public.tsv'
    h=meta('rv_hashes',I)
    assert digest(src)==h['stripped_table_sha256'] and digest(I/'tau_lick.tsv')==h['binned_input_sha256']
    x=pd.read_csv(src,sep='\t')
    assert len(x)==638 and (x.Name==10700).all()
    x['t']=x.JD+2400000.
    x['era']='CCD'+x.CCD.astype(str)
    early=(x.CCD==8)&(x.t<2451910.5)
    assert early.sum()==97
    x.loc[early,'era']='early_label8'
    x['night']=np.floor(x.t).astype(int)
    assert np.isfinite(x.RVel+x.e_RVel+x.t).all() and (x.e_RVel>0).all()
    rows=[]
    for (era,night),v in x.groupby(['era','night']):
        w=v.e_RVel.values**-2
        rows.append(dict(HD=10700,era=era,night=night,t=np.average(v.t,weights=w),rv=np.average(v.RVel,weights=w),
                         sigma=1./np.sqrt(w.sum()),n=len(v)))
    bins=pd.DataFrame(rows).sort_values('t').reset_index(drop=True)
    ref=table('tau_lick',I)
    assert bins.era.equals(ref.era) and len(bins)==608 and sum(bins.n)==638
    for col in ['HD','night','n']:np.testing.assert_array_equal(bins[col],ref[col])
    # The original input was printed to 14 significant digits (one step is 1e-7 day).
    np.testing.assert_allclose(bins.t,ref.t,rtol=0.,atol=5.1e-8)
    np.testing.assert_allclose(bins.t.map(lambda x:float(format(x,'.14g'))),ref.t,rtol=0.,atol=5.e-10)
    np.testing.assert_allclose(bins[['rv','sigma']],ref[['rv','sigma']],rtol=0.,atol=1.e-10)
    rng=np.random.default_rng(10700242)
    s=tau_star()
    result=[]
    for case in ['standard','long_blocks','unweighted','quadratic','omit_early8','merge_label8']:
        d=ref if case!='omit_early8' else ref[ref.era!='early_label8']
        era=d.era if case!='merge_label8' else d.era.replace('early_label8','CCD8')
        t=d.t.values
        z=(t-t.mean())/3652.5
        X=np.c_[pd.get_dummies(era,dtype=float),z]
        if case=='quadratic':X=np.c_[X,z*z]
        width=365.25 if case=='long_blocks' else 90.
        w=np.ones(len(t)) if case=='unweighted' else 1./np.hypot(d.sigma.values,5.)
        r=veclimit(X,t,d.rv.values,w,385.2,rng,width)
        asini=r['K95']*385.2*86400/(2*np.pi*AU)*1000*s.st.parallax
        result.append(dict(case=case,n=int(d.n.sum()),bins=len(d),eras=era.nunique(),blocks_days=width,
                           span_years=np.ptp(t)/365.25,**r,asini95=asini))
    q=pd.DataFrame(result)
    ref=table('tau_lick_limits',ROOT/'training/inputs')
    # The earlier training release used the main catalogue parallax. The
    # target check quotes a separate, fixed distance scale for the 385-d test.
    p_main=table('stellar',ROOT/'training/inputs').set_index('source_id').loc[TAU,'parallax']
    q['parallax']=s.st.parallax
    q['asini95_catalogue']=q.asini95*p_main/s.st.parallax
    assert ref['case'].tolist()==q['case'].tolist()[:5]
    close(ref[['K','K95','radius']],q.iloc[:5][['K','K95','radius']])
    close(ref.asini95,q.asini95_catalogue[:5])
    close(q.asini95.iloc[0],meta('rv_check')['asini95'])
    store_table('lick_checks',q)
    print(q[['case','n','bins','eras','K','K95']].round(4).to_string(index=False))
if __name__=='__main__':run()

