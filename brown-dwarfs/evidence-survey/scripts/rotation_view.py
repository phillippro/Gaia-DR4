"""Report J1316 light-ratio fits, held-out images and paired orbits.

All likelihood ratios in rotation_[signal,mass] replace the linked_*
calculation. They share the B image data and must not be multiplied.
"""
from linked_view import primary,mass as linked_mass
from state_view import aggregate,combined
from pair_views import *
import numpy as np
def duplicate():
    p=read(W+'host_two_sources.csv')
    a=read(W+'host_two_visits.csv')
    h=read(W+'host_two_summary.csv')
    assert len(a)==312==len(set(q['tid']for q in a))
    core=[r for r in a if int(r['same'])];other=[r for r in a if not int(r['same'])]
    assert len(core)==255 and all(int(r['sm_equal'])==int(r['af19_equal'])==1 for r in core)
    assert sum(floats(core,'agis'))==1838
    assert sum(floats(core,'compared'))==1907 and max(floats(core,'max_d_e'))==0
    assert len(other)==len(set(q['primary_tid']for q in other))==57
    assert all(q['primary_row']==q['row'] and q['fov']==q['fov0']for q in other)
    assert sum(floats(other,'af29'))==0 and sum(floats(other,'agis'))==0
    assert max(floats(other,'sep_s'))<.005 and len(h)==3
    for s,v in [('summary',h),('visits',a),('sources',p)]:summary('duplicate_host_'+s,v)
def flux():
    t=read(W+'rotation_index.csv')
    assert len(t)==97 and len(set(x['tid']for x in t))==97
    for key,n in [('index',97),('amplitude',15),('fine',5)]:
        r=read(W+'rotation_'+key+'.csv')
        assert len(r)==n
        summary('rotation_'+key,r)
    allf=[];allv=[]
    for tag,n in [('vrPilot',3),('vrTest',24),('vrCal',15),('vrProfile',27)]:
        g=rows(tag,'fit');v=rows(tag,'vis')
        assert len(g)==n and len(v)==n*92
        allf+=g;allv+=v
    G='code shape lam'
    vi=group(allv,G);d0={r['code']:r for r in allf if r['shape']=='none'}
    ref={(r['code'],r['tid']):r for r in allv if r['shape']=='none'}
    assert len(vi)==len(allf)==69 and len(ref)==4*92
    for k,x in [('check',1.e-6),('verify',1.e-5),('error',2.e-5),('jacobian',1.e-5)]:bound(allf,k,x)
    for r in allf:
        label=tuple(r[x] for x in G.split())
        v=vi.pop(label)
        assert int(r['bad'])==0 and int(r['status'])>0 and float(r['penalty'])<1.e-5
        assert len(v)==len(set(x['tid']for x in v))==92==int(r['nvisit'])
        assert int(r['nccd'])==sum(floats(v,'ccds'))==692
        assert abs(sum(floats(v,'gain'))-float(r['loss']))<1.e-5
        base=d0[r['code']]
        gain=float(base['loss'])-float(r['loss'])
        for z in v:
            old=ref[z['code'],z['tid']]
            z['improved']=float(old['gain'])-float(z['gain'])
            z['loss']=z['gain']
        y=floats(v,'improved')
        assert abs(sum(y)-gain)<1.e-5
        r.update(delta_loss=gain,better=sum(x>0 for x in y),largest=max(y),without_best=gain-max(y),
                 worst=min(y),d_mass=float(r['mass'])-float(base['mass']),dP=float(r['period'])-float(base['period']))
    summary('rotation_image',allf)
    summary('rotation_visits',[{k:x for k,x in r.items()if k!='gain'} for r in allv])
    p=[]
    for shape in ('two','rot','leave'):
        s=[r for r in allf if r['shape']==shape and r['code']=='a1']
        z=min(s,key=lambda r:float(r['loss']))
        # Only a local quadratic interpolation in the amplitude. Do
        # not interpret curvature as a posterior measurement error.
        y=[r for r in s if abs(float(r['lam'])-float(z['lam']))<.151]
        assert len(y)>=3
        a,b,c=np.polyfit(floats(y,'lam'),floats(y,'loss'),2)
        f=-b/(2.*a)
        assert a>0 and min(floats(y,'lam'))<f<max(floats(y,'lam'))
        p.append(dict(shape=shape,best_grid=z['lam'],best_loss=z['loss'],interp=f,loss=c-a*f*f,curvature=2.*a,
                      fixed=next(t['loss'] for t in s if float(t['lam'])==1.)))
    summary('rotation_profile',p)
def tests():
    g=rows('vrCap','search');u=rows('vrCap','fixed')
    assert len(g)==9 and len(u)==72
    bound(g,'maxgap',1.1e-6)
    for r in g:
        assert float(r['power'])<float(r['free'])+1.e-6
        assert abs(float(r['tail'])-(1.+int(r['exceed']))/(1.+int(r['reps'])))<1.e-12
    summary('rotation_search',g);summary('rotation_specific',u)
def validate(full):
    f=rows('vrPredict','train');t=rows('vrPredict','visits')
    n=4 if full else 1
    if full:f.extend(rows('vrIndependent','train'));t.extend(rows('vrIndependent','visits'))
    assert len(f)==n*105 and len(t)==n*92*3*7
    v=group(t,'code scheme trial fold')
    bound(f,'verify',1.e-6);bound(f,'jac',1.e-5)
    for r in f:
        i=tuple(r[k]for k in ('code','scheme','trial','fold'))
        a=v.pop(i)
        assert len(a)==int(r['ntest']) and int(r['ntest'])+int(r['ntrain'])+int(r['buffer'])==92
        assert abs(float(r['gain'])-sum(floats(a,'gain')))<1.e-5
        assert abs(float(r['test'])-sum(floats(a,'loss')))<1.e-5
        r['flag']=int(int(r['status'])<=0 or r['rank']!=r['pars']or int(r['bad'])>0 or float(r['penalty'])>1.e-6)
    assert not v
    tab=[];x=group(t,'code scheme trial')
    for lab,g in labels(f,'code scheme trial'):
        a=x.pop(tuple(lab.values()))
        assert len(g)==5 and len(a)==len(set(q['tid']for q in a))==92
        gain=floats(g,'gain');vis=floats(a,'gain')
        tab.append(dict(**lab,n=len(gain),flag=sum(r['flag'] for r in g),gain=sum(gain),win=sum(u>0. for u in gain),
                 worst=min(gain),best=max(gain),omit=sum(gain)-max(gain),vis=sum(u>0. for u in vis),max_vis=max(vis),
                 min_vis=min(vis),med_lam=median(floats(g,'lam')),sd_lam=stdev(floats(g,'lam')),
                 min_mass=min(floats(g,'mass')),max_mass=max(floats(g,'mass'))))
    for key,a in [('cv',tab),('folds',f),('predictions',t)]:
        summary('rotation_'+key,a)
    print('flagged predictive fits',sum(r['flag']for r in f))
if __name__=='__main__':
    duplicate();flux();tests()
    full='--full'in sys.argv
    validate(full)
    aggregate(True,{'vrState':(8,8)},'rotation')
    combined('vrLink','rotation')
    primary([('vrSignals',768,8)],'rotation')
    if full:linked_mass(True,'vrMass','rotation')
