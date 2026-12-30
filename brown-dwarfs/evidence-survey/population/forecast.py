"""Design forecasts on different imaging targets. Never add to observed likelihoods."""
from files import *
from counts import upper
from math import prod,ceil,log1p
def run():
    grid=read(I/'forecast.csv')
    rows=[]
    for sigma in (10,20,30,50):
        allrows=[t for t in grid if t['sigma']==str(sigma)]
        good=[t for t in allrows if int(t['min_valid'])>=500]
        assert len(allrows)==14 and len(good)==13
        assert [t['hd']for t in allrows if t not in good]==['4747']
        assert all(int(t['kept'])==0 for t in allrows if t not in good)
        assert all(0<=float(t['right14'])<=float(t['passes14'])<=float(t['passes'])<=1. for t in good)
        for kind in ('passes14','passes'):
            d=[float(t[kind]) for t in good]
            c=[float(t['right14' if kind=='passes14'else 'right']) for t in good]
            miss=lambda v,f:prod(1.-p*f for p in v)
            rec=upper(d)
            assert (rec is None and miss(d,1.)>.05)or abs(miss(d,rec)-.05)<1.e-10
            rows.append(dict(microarcsec=sigma,threshold=kind,n=len(good),m_J=.4,days=277.59,
               expected_flags_all=sum(d),expected_right_all=sum(c),chance_host_flag_at_f10=1.-miss(d,.1),
               chance_correct_at_f10=1.-miss(c,.1),p_no_flags_if_all=miss(d,1.),zero_flag_upper95=rec))
    save(O/'forecast.csv',rows)
    for x in rows:
        if x['threshold']=='passes14':print(x['microarcsec'],x['chance_correct_at_f10'],x['zero_flag_upper95'])
    sizes=[]
    for d in (.1,.25,.5,.8,1.):
        for f in (.05,.1,.2):
            n=ceil(math.log(.05)/log1p(-f*d))
            assert (1.-f*d)**n<=.05<(1.-f*d)**(n-1)
            sizes.append(dict(efficiency=d,goal_fraction=f,targets=n))
    save(O/'survey_size.csv',sizes)
if __name__=='__main__':run()
