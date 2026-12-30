"""Convert simulated recoveries at fixed sky amplitude to conditional mass.

For given parallax and period alpha = q (M_B/M_sun)**(1/3) P_yr**(2/3)
parallax, q=m/M_B, M_B total subsystem mass. Keep raw probabilities and
their Monte Carlo scatter, distinct from evidence or posterior intervals.
"""
from robust_summary import *
from statistics import stdev
import numpy as np
def cross(q,y,target):
    # First interpolated crossing after which the remaining grid stays
    # above the completeness target. No extrapolations or smoothing.
    fails=np.flatnonzero(y<target)
    if not len(fails) or fails[-1]>=len(q)-1:return float('nan')
    i=fails[-1];return q[i]+(q[i+1]-q[i])*(target-y[i])/(y[i+1]-y[i])
def curves():
    x=stack('paired/curve/*.csv');assert len(x)==24*594
    cols='setting law band q50'
    fields=['detect','recover','alias','as_quiet']
    out=[];local=[]
    for key,g in group(x,cols).items():
        u=dict(zip(cols.split(),key));u.update(lo=g[0]['lo'],hi=g[0]['hi'],q50=float(g[0]['q50']),m50=float(g[0]['m50']))
        assert set(floats(g,'rep'))==set(range(8)) and len(g)==8
        assert len(set(floats(g,'B99')))==1 and len(set(floats(g,'dB')))==1
        u.update(n=int(sum(floats(g,'n'))),alpha=median(floats(g,'alpha')),cut=g[0]['B99'],observed=g[0]['dB'])
        for f in fields:
            a=[float(v[f])/int(v['n']) for v in g];u[f]=sum(floats(g,f))/u['n']
            u[f+'_sem']=stdev(a)/sqrt(len(a))
            u[f+'_lo']=min(a);u[f+'_hi']=max(a)
        assert abs(u['detect']-u['recover']-u['alias'])<1.e-8
        out.append(u)
    out.sort(key=lambda r:(r['setting'],r['law'],r['band'],r['q50']))
    summary('g210_curve',out)
    grid=[];near=[]
    for groupkey,g in group(out,'setting law band').items():
        assert len(g)==33
        meta=dict(zip(('setting','law','band'),groupkey))
        q=np.array([r['q50'] for r in g]);assert np.all(np.diff(q)>0.)
        a=np.array([r['alpha'] for r in g])
        for M in (25.,50.,75.):
            unit=M*(50./M)**(1./3)
            m=q*unit
            u=dict(**meta,MB=M,n=g[0]['n'],false_B=g[0]['detect'],cut=g[0]['cut'],D=g[0]['observed'])
            mmax=0.10*M
            assert min(abs(m-mmax))<1.e-10
            for f in ('recover','detect','as_quiet'):
                y=np.array([r[f] for r in g])
                for level in ([.5,.9,.95] if f!='as_quiet' else [.05]):
                    value=cross(q,y,level) if f!='as_quiet' else cross(q,-y,-level)
                    name=f+str(round(100*level))
                    u['alpha_'+name]=value*a[-1]/q[-1]
                    u['m_'+name]=value*unit
                    u['in_prior_'+name]=int(value*unit<=mmax+1.e-9)
                for frac in [.03,.05,.08,.10]:
                    i=np.argmin(abs(m-frac*M));assert abs(m[i]-frac*M)<1.e-10
                    u[f+'_%02d'%round(100*frac)]=y[i]
            grid.append(u)
            if meta['band']=='all':
                for point in [1.5,2.5,3.,3.5,4.,4.5,5.,6.,7.,7.5]:
                    if point>mmax:continue
                    y=dict(**meta,MB=M,m=point,q=point/M,q50=point/unit,alpha=np.interp(point,m,a))
                    for f in fields:y[f]=np.interp(point,m,[r[f] for r in g])
                    near.append(y)
    summary('g210_completeness',grid)
    summary('g210_mass',near)
if __name__=='__main__':curves()

