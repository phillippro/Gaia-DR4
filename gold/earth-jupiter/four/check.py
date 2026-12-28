"""Verify denominators, thresholds, matched counts and posterior tables offline."""
from rates import *
def check():
    d=read('response.csv.gz')
    e=read('small_equal_response.csv.gz')
    h=read('small_response.csv.gz')
    for f,table,counts in [(d,'performance.csv',[400,300,300,600]),(e,'small_equal_performance.csv',[150,180,150,180]),(h,'small_performance.csv',[150,180,150,180])]:
        small=f is not d
        summary=read(table).rename(columns={'band':'case'}).set_index(['case','arm'])
        for key,z in f.groupby(['case','arm']):
            r=summary.loc[key]
            assert len(z)==z.name.nunique()==490
            for kind in ('r','c'):
                for i in range(4):assert (z[[f'{kind}{i}{j}' for j in range(4)]].sum(axis=1)==counts[i]).all()
            mat(z)
            np.testing.assert_allclose(z.c33.mean()/counts[-1],r.joint if small else r.both)
            np.testing.assert_allclose(z[[('se' if small else 'y')+str(i) for i in range(4)]].sum(axis=1),1)
            if f is e:
                assert r.any_blank==r.pair_on_single==.01
                assert (z.r00.sum()==72765)
                np.testing.assert_allclose(r.pair_chance,z.n_pairchance.sum()/73500)
            elif key[0]=='exact':
                assert r.null_fpr==r.single_pair==.01
                assert z.n0.sum()==1960 and z.n1.sum()==2940
    for src,mode,classification,order,file in [(d,'exact','y',18,'rates.csv'),(e,'compact','se',17,'small_equal_rates.csv')]:
        ref=read(file)
        z=src[(src['case']==mode)&(src.arm=='HGR')]
        fit=run(z,mode,classification,order)
        for row in fit:
            old=ref[(ref.arm=='HGR')&(ref['case']==mode)&(ref.classification==classification)&(ref.prior==row['prior'])].iloc[0]
            for key in ['R025','R50','R975','Pr_plus','gap50']:np.testing.assert_allclose(old[key],row[key],atol=1.e-5)
    assert set(read('expanded.csv').N)=={14330,15249}
    p=read('forecast.csv')
    assert p.power3.between(0,1).all()
    assert len(d)==11760 and len(e)==5880
    print('OK. Verified per-star counts, aggregate matches, empirical false alarms, HGR posteriors and parent counts.')
if __name__=='__main__':check()
