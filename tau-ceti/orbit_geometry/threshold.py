"""Bracket the largest radius at which any permitted track can improve the score.

A threshold for the observed prediction metric, not a statistical upper limit.
"""
from envelope import *
from sensitivity import bracket

def limits(d,tag,half,K):
    r=d[tag+'_held'].to_numpy()
    sel=GRID[abs(GRID-DAYS)<=half+1.e-9]
    g=Geometry(d,'base',sel)
    r0=rms(r)
    steps=[]
    def test(alpha):
        lo,hi=bracket(g,r[None,:],alpha,K,steps=1024)
        x,y=lo[0],hi[0]
        if x<=0 and y>=0:
            a=evaluate(g,r,alpha,[K])[K]
            x=max(x,a.low.min()**2-r0**2)
            y=min(y,a.upper.min()**2-r0**2)
        assert x<=y+1.e-6
        steps.append(dict(tag=tag,half_width=half,K_limit=K,alpha=alpha,lower_excess_sq=x,upper_excess_sq=y))
        return x,y
    left,right=25.,1000.
    assert test(left)[1]<0 and test(right)[0]>0
    # Keep both endpoints valid. A shrinking interval is not assumed to
    # imply anything about the likelihood or a confidence level.
    for _ in range(32):
        if right-left<.25:break
        gap=right-left
        m=(left+right)/2
        a,b=test(m)
        if b<0:left=m
        elif a>0:right=m
        else:
            q0,q1=m-gap/4,m+gap/4
            if test(q0)[1]<0:left=q0
            if test(q1)[0]>0:right=q1
            if right-left>=gap-1.e-10:break
    witness=evaluate(g,r,left,[K])[K]
    row=witness.loc[witness.upper.idxmin()]
    assert row.upper<r0
    return dict(tag=tag,half_width=half,K_limit=K,can_improve=left,cannot_improve=right,
                trial_period=row.days,trial_K=row.K_example,trial_RMS=row.upper,reference=r0),steps
def run():
    d,c=get()
    out=[];hist=[]
    for tag in TAGS:
        for half in (0.,5.8,11.6):
            for k in ([5.] if half<11.6 else [0.,5.,10.]):
                a,h=limits(d,tag,half,k)
                print(tag,half,k,round(a['can_improve'],2),round(a['cannot_improve'],2))
                out.append(a);hist.extend(h)
    save('thresholds',out)
    save('threshold_checks',hist)
if __name__=='__main__':run()

