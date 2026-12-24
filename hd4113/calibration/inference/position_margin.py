"""Independent or shared-calibration design for a new C-A astrometric epoch.

The sign of a projection discriminates two conditional predictions. The
input distributions use different SPHERE measurements. Neither equal
weights in this exercise nor its accuracy imply odds for the two models.
No measured positions enter here except the existing 2024 pair.
"""
import csv, json
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from predictions import en, read, stats, table, PAPER, DATES, XY, pa, verify

OBS=PAPER/'observing'
CASES=['extended','extended_old']


def conditional(case,d,xy,share):
    """Condition a future additive calibration offset on the 2024 pair.
    New instrumental variance is added separately. The same loading on the
    two coordinates is a test of a shared offset, not instrument metrology.
    """
    if not share:
        return xy,np.zeros((2,2))
    info=stats(case)['input']
    assert info['labels'][-2:]==['GRAVITY1','GRAVITY2']
    np.testing.assert_array_equal(info['days'][-2:],DATES)
    np.testing.assert_array_equal(info['xy'][-2:],XY)
    v=np.array(info['image_cov'])[-4:,-4:]
    b=v[:2,-2:]
    np.testing.assert_allclose(b,.01*np.eye(2),rtol=0,atol=2.e-14)
    cross=np.hstack([b,b])
    r=(XY-en(d,DATES)).reshape(len(xy),4)
    # Full Gaussian conditioning of a future epoch with the same angular
    # offset as both earlier epochs. Check with the independent-increment
    # parameterization of the common offset.
    h=np.linalg.solve(v,cross.T)
    q=b-cross@h
    m=r@h
    U=np.vstack([np.eye(2),np.eye(2)])
    J=np.linalg.solve(v-U@b@U.T,U)
    P=np.linalg.inv(np.linalg.inv(b)+J.T@U)
    np.testing.assert_allclose(q,P,atol=1.e-13,rtol=0.)
    np.testing.assert_allclose(m,r@J@P,atol=2.e-13,rtol=0.)
    return xy+m[:,None,:],q


def margin(left,right,extra,level=.95):
    """Forecast the reliability of a nearest-center decision along one axis.

    For each posterior predictive draw integrate future Gaussian noise
    analytically. Positive drift subtracts the same projected distance from
    each side toward the competing prediction (a worst-case bound).
    """
    centres=np.stack([np.median(x,axis=0) for x in (left,right)])
    a,b=centres
    mid=(a+b)/2
    gap=float(np.linalg.norm(a-b))
    u=(a-b)/gap
    assert abs(np.linalg.norm(u)-1.)<1.e-10
    s=[(left-mid)@u,(mid-right)@u]
    additional=[u@v@u for v in extra]
    def acc(j,sd,drift=0.):
        return float(ndtr((s[j]-drift)/np.sqrt(sd**2+additional[j])).mean())
    def both(sd,drift=0.):return min(acc(0,sd,drift),acc(1,sd,drift))
    bound=brentq(lambda sd:both(sd)-level,1.e-4,20.)
    result=dict(separation_mas=gap,angle_change_deg=float(pa(a)-pa(b)),
                E_component=u[0],N_component=u[1],midpoint_E=mid[0],midpoint_N=mid[1],
                limit_95_mas=bound)
    for sd in [.2,1.,2.,3.]:
        k=str(sd).replace('.','p')
        result['p_correct_ref_'+k]=acc(0,sd)
        result['p_correct_old_'+k]=acc(1,sd)
        result['max_bias_95_mas_'+k]=max(0.,brentq(lambda bias:both(sd,bias)-level,-20.,20.))
    return result


def run():
    dates=list(csv.DictReader((OBS/'gravity.csv').open()))
    time=np.asarray([float(r['BJD_TDB']) for r in dates])
    draws=[read(k) for k in CASES]
    xy=[en(d,time) for d in draws]
    for d in draws:verify(d,time)
    records=[]
    for shared in [False,True]:
        forecast,extra=zip(*(conditional(k,d,x,shared) for k,d,x in zip(CASES,draws,xy)))
        for j,date in enumerate(dates):
            x=[p[:,j] for p in forecast]
            r=margin(*x,extra)
            # Recompute on each of the four independent chain groups.
            group=[margin(*(a[b['chain']//6==i] for a,b in zip(x,draws)),extra)['limit_95_mas']
                   for i in range(4)]
            records.append(dict(example_UTC=date['example_UTC'],share_2024=int(shared),
                         **r,min_group_limit=min(group),max_group_limit=max(group)))
            if j==1:print(records[-1],flush=True)
    table(OBS/'position_precision.csv',records)


if __name__=='__main__':run()
