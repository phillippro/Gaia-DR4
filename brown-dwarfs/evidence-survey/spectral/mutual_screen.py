"""Check the longevity of distinct velocity fits with mutual interactions.

This finite-span test cannot certify long-term stability. Its input is a
set of local fits, with no interpretation as samples from a mass prior or
posterior. It screens both future and past from the fitted initial epoch.
"""
from mutual_fit import *
from collections import defaultdict
def fits(key,tag):
    a=[]
    for path in sorted(base.glob('fit_%s_%s_*.csv'%(key,tag))):
        for q in csv.DictReader(path.open()):
            assert q['tag']==tag
            q['score']=float(q['chi'])
            q['params']=np.array([float(q['u%d'%i]) for i in range(int(q['nvar'])-1)])
            a.append(q)
    assert a
    return sorted(a,key=lambda r:r['score'])
def unique(a,cut=50.,n=32):
    sel=[]
    for r in a:
        if r['score']>=cut or r['accurate']!='1':continue
        x=r['params']
        def duplicate(y):
            d=x-y;d[[2,5]]=(d[[2,5]]+np.pi)%TAU-np.pi
            return max(abs(d/sc[:len(x)]))<.03
        if not any(duplicate(q['params']) for q in sel):sel.append(r)
        if len(sel)>=n:break
    return sel
def checkspan(x,q,dt,epsilon=1.e-9):
    s,m=initial(x,*q,epsilon=epsilon);E0=s.energy()
    s.exit_max_distance=20.*m['a_out'];s.exit_min_distance=m['hill']
    first=-1.;pair='none';end='end'
    while True:
        try:s.integrate(dt*YR)
        except rebound.Encounter:
            r=pdist(xyz(s));which=['B-in','B-out','in-out'][np.argmin(r)]
            if first<0.:
                first=abs(s.t);pair=which;s.exit_min_distance=.00105
                if min(r)>.00105:continue
            end='close_'+which
        except rebound.Escape:end='far'
        break
    delta=abs(s.energy()/E0-1.)
    assert delta<1.e-4
    a,b=s.orbits()
    intact=end=='end' and a.e<1. and b.e<1. and 0.<a.a<b.a
    keep=intact and max(abs(a.a/m['a_in']-1.),abs(b.a/m['a_out']-1.))<.2
    return dict(approach=pair,first_warning=first,stop=abs(s.t),outcome=end,energy=delta,retained=int(keep),
          a_in_last=a.a,a_out_last=b.a,e_in_last=a.e,e_out_last=b.e)
def test(ix,taglist,key,dt):
    j,k=divmod(ix,3);tag=taglist.split(',')[j];lab=['CC','EC','EE'][k]
    q=pars(tag);a=[z for z in fits(key,tag) if z['model']==lab]
    tic=time.time()
    rows=[];u=unique(a)
    for i,r in enumerate(u):
        z={k:v for k,v in r.items() if k!='params'}
        x=decode(r['params'])
        z.update(rank=i,years=dt,tried=len(a),tested=len(u))
        for sign,prefix in [(1,'forward'),(-1,'reverse')]:
            res=checkspan(x,q,sign*dt)
            z.update({prefix+'_'+k:b for k,b in res.items()})
        z.update(retain_both=int(z['forward_retained'] and z['reverse_retained']),
              clean=int(z['forward_approach']=='none' and z['reverse_approach']=='none'))
        if i==0 or z['retain_both']:
            v=forward(x,q,eps=1.e-10);y=independent(x,q)
            delta=max(abs(v-y));z.update(velocity_check=delta)
            print(tag,lab,i,z['chi'],z['retain_both'],z['clean'],delta,time.time()-tic,flush=True)
        rows.append(z)
    write_rows('screen_%s_%s_%s'%(key,tag,lab),rows)
    print('finished',len(a),len(rows),time.time()-tic,flush=True)
if __name__=='__main__':test(int(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]))
