"""Rank AL 189 binary tests by their worst conditional power across fitted alternatives."""
from robust_summary import *
def view():
    checks=stack('al189/future_check_*.csv')
    assert len(checks)==24 and max(floats(checks,'orbit_max')+floats(checks,'flip_max'))<1.e-8
    summary('al_prediction_checks',checks)
    days=stack('al189/future_day_*.csv')
    pairs=stack('al189/future_pair_*.csv')
    assert len(days)==36*7
    summary('al_predictions',days);summary('al_pair_power',pairs)
    robust=[]
    for (d,),g in sorted(group(days,'date').items()):
        assert len(g)==7
        z=dict(date=d)
        light=[r for r in g if r['mag50']!=''];assert len(light)==2
        main,=[r for r in g if r['tag']=='bright']
        for k in ['sep05','sep16','sep50','sep84','sep95','split05','split16','split50','split84','split95','mag16','mag50','mag84']:
            z[k]=main[k]
        for k in ('rho5','rho10','rho15','rho20','dv5','dv10','dv15','K3separated','K5separated','K3lines','K5lines'):
            z[k]=min(floats(light if k[0]=='K' else g,k));z[k+'_bright']=float(main[k])
        robust.append(z)
    summary('al_by_date',robust)
    schedule=[]
    for (a,b),g in sorted(group(pairs,'date1 date2').items()):
        assert len(g)==7 and len(set((r['tag'],r['model']) for r in g))==7
        z=dict(date1=a,date2=b,days=g[0]['days'])
        main,=[r for r in g if r['tag']=='bright']
        for k in ['power250','power500','power1000','p1','p3','p5']:
            vals=floats(g,k)
            z[k+'_low']=min(vals);z[k+'_high']=max(vals);z[k+'_bright']=main[k]
            if k.startswith('power'):z[k+'_single']=min(floats(g,k+'_min'))
        for k in ['rv05','rv16','rv50','rv84','rv95']:z[k]=main[k]
        schedule.append(z)
    schedule.sort(key=lambda z:-z['power500_low'])
    summary('al_by_pair',schedule)
    best=[]
    for end in ('2027-07','2028','2029','2030'):
        dates=[r for r in schedule if r['date2']<end]
        for prop in ['power250','power500','power1000']:
            m=max(dates,key=lambda z:z[prop+'_low'])
            best.append(dict(before=end,criterion=prop,**m))
    summary('al_choices',best)
if __name__=='__main__':view()
