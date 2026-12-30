"""Conditional absolute-astrometry check of the putative 14 d event."""
from pair_views import *
import numpy as np
def run():
    group=[];raw=rows('eclipseOrbit','timing')
    spec='tag src shape lam component primary mode period epoch e mass rho form'
    assert len(raw)==32*8*3*2*2
    bound(raw,'equal',2.e-7);bound(raw,'direct',1.e-5);bound(raw,'state',1.e-5)
    for lab,h in labels(raw,spec):
        assert len(h)==len(set(r['seed']for r in h))==len(set(r['rep']for r in h))==8
        # Some combinations of host, component and mass cannot
        # reproduce the same relative signal within the planetary cap.
        good=[r for r in h if int(r['accepted'])>0]
        for r in h:
            assert int(r['N'])==8192 and int(r['accepted'])/8192.==float(r['support'])
            assert bool(r['A'])==bool(r in good)
        tot=sum(floats(h,'N'));n=sum(floats(h,'accepted'))
        row=dict(**lab,states=tot,accepted=n,reps=len(good),fraction=n/tot)
        if not good:
            assert lab['form']=='common'
            group.append(dict(**row,status='no_draws',alert=0))
            continue
        keys=['null','B','A']
        pairs=[('B','null','B0'),('A','null','A0')]
        if lab['form']=='common':pairs+=[('B','A','BA')]
        else:keys.append('both');pairs+=[('both','A','bothA')]
        for a,b,c in pairs:contrast(row,good,a,b,c,'accepted')
        for a in keys:
            w=np.array([float(r[a])+log(float(r['accepted']))for r in good])
            w=np.exp(w-lse(w))
            row[a+'_ess']=1./sum(w**2/floats(good,a+'_ess'))
            row[a+'_peak']=max(w*floats(good,a+'_peak'))
        row['min_ess']=min(row[a+'_ess']for a in keys)
        row['max_share']=max(row[a+'_peak']for a in keys)
        row['min_ess_B0']=min(row[a+'_ess']for a in ('null','B'))
        row['peak_B0']=max(row[a+'_peak']for a in ('null','B'))
        qmid(row,good,'mp amp K scale axis')
        assert abs(row['mp50']-float(row['mass']))<1.e-7
        row['alert']=int(len(good)<8 or row['min_ess']<800. or row['max_share']>.025)
        row['status']='thin'if row['alert']else 'ok'
        group.append(row)
    assert len(group)==384
    summary('dip_astrometry',group)
    comp=[]
    for lab,g in labels(group,'mode form mass rho'):
        ok=[r for r in g if r['status']=='ok']
        possible=[r for r in g if r['status']!='no_draws']
        d=dict(**lab,total=len(g),possible=len(possible),stable=len(ok))
        assert len(g)==4
        for k in ('fraction','min_ess','max_share','BF_B0','BF_A0','BF_BA','BF_bothA','se_B0','se_A0','se_BA','se_bothA',
                  'K50','amp50','axis50'):
            x=floats(ok,k)if ok and k in ok[0]else []
            if x:d[k+'_lo']=min(x);d[k+'_hi']=max(x)
        comp.append(d)
    summary('dip_astrometry_ranges',comp)
    for m in ('common','independent'):
        print(m,[(s,sum(t['status']==s and t['form']==m for t in group))for s in ('no_draws','thin','ok')])
if __name__=='__main__':run()
