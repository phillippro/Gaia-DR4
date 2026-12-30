"""Frequentist check using the saved blind searches, never a period-match cut."""
from files import *
from collections import defaultdict
from math import log,exp,prod
def keysets(records):
    reference=[k for k,v in records.items()if int(v['reference'])]
    mass=[k for k,v in records.items()if int(v['mass_cut'])]
    whole=[k for k,v in records.items()if int(v['eligible'])]
    assert (len(reference),len(mass),len(whole))==(22,41,58)
    assert set(reference)<=set(mass)<=set(whole)
    return dict(ref22=reference,mass41=mass,mixed58=whole,
        first11=[k for k in reference if records[k]['group']!='cold'],
        wide11=[k for k in reference if records[k]['group']=='cold'])
def upper(e,alpha=.05):
    # Ignoring false flags on the empty systems bounds P(zero reports) above.
    # With no crossing, even f=1 is not rejected.
    p0=lambda f:prod(1-f*x for x in e)
    assert all(0<=x<=1 for x in e)
    if p0(1.)>alpha:return None
    lo,hi=0.,1.
    for _ in range(60):
        f=(lo+hi)*.5
        if p0(f)>alpha:lo=f
        else:hi=f
    assert abs(p0(hi)-alpha)<1.e-10
    return hi
def run():
    raw=read(I/'responses.csv')
    q={r['key']:r for r in read(I/'sample.csv')}
    groups=keysets(q)
    t={(v['key'],v['mode']):v for v in read(I/'tests.csv')}
    cells={(v['key'],v['mode'],float(v['q']),int(float(v['lo']))):v for v in raw}
    assert len(cells)==len(raw)==2124
    assert len(t)==len(q)*3==177
    out=[];stars=[];omit=[]
    for group,keys in groups.items():
        for mode in ['solo','shared','angle']:
            flags=[k for k in keys if int(t[k,mode]['passed'])]
            for ratio in [.003,.01,.03,.1]:
                for lo,hi in [(10,30),(30,100),(100,300),(10,300)]:
                    detect=[];match=[];noise=[]
                    for k in keys:
                        rows=[cells[k,mode,ratio,j]for j in [10,30,100] if lo<=j<hi]
                        wt=[log(float(v['hi'])/float(v['lo']))/log(hi/lo)for v in rows]
                        assert abs(sum(wt)-1.)<1.e-10
                        def average(name):
                            return sum(w*int(v[name])/int(v['n'])for w,v in zip(wt,rows))
                        d=average('detections');m=average('matches');a=average('signs')
                        assert 0<=m<=d<=1.
                        detect.append(d);match.append(m);noise.append(a)
                        if group=='ref22'and ratio in (.1,.03)and lo==100:
                            stars.append(dict(key=k,name=q[k]['system'],mode=mode,q=ratio,massB=q[k]['MB'],
                                    satellite=ratio*float(q[k]['MB']),fraction=d,period_match=m,sign=a,
                                    observed=t[k,mode]['dB'],cut=t[k,mode]['cut'],report=int(k in flags)))
                    ceiling=None if flags else upper(detect)
                    signlimit=None if flags else upper(noise)
                    p0=prod(1-x for x in detect)
                    out.append(dict(sample=group,n=len(keys),mode=mode,q=ratio,low=lo,high=hi,
                        n_flags=len(flags),flags=' '.join(flags),sum_power=sum(detect),sum_matches=sum(match),
                        p0_upper_at_all=p0,upper95=ceiling,sign_upper95=signlimit))
                    if group=='ref22'and ratio==.1 and lo==100:
                        assert not flags
                        for j,k in enumerate(keys):
                            omit.append(dict(mode=mode,dropped=k,upper95=upper(detect[:j]+detect[j+1:])))
                        ids=sorted(range(len(keys)),key=lambda j:-detect[j])[:3]
                        omit.append(dict(mode=mode,dropped=' '.join(keys[j]for j in ids),
                                         upper95=upper([x for j,x in enumerate(detect)if j not in ids])))
    save(O/'flag_limits.csv',out)
    save(O/'flag_sensitivity.csv',omit)
    save(O/'detection_by_target.csv',stars)
    assert abs(upper([1.]*22)-(1-.05**(1./22)))<1.e-12
    assert upper([0.]*22)is None
    print('Recovery rows',len(raw),'comparisons',len(out))
if __name__=='__main__':run()
