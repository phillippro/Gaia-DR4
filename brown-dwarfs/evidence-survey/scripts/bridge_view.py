"""Integrate J2325's period strata and retain independent-run uncertainty.

Every conditional comparison uses the same mass and orbit support in
the numerator and denominator. The evidence includes the prior width of
each stratum. The mass-order constraint has different conditional
normalization, which is restored in comparisons of its probability.
"""
from ground_view import *
from scipy.special import logsumexp
from math import log,exp
import sys
L=S/'cold/windows'
TASKS={'pathSignal':48,'pathFluxOrdered':24,'pathFluxFree':24,
       'pathProfiles':96,'pathColors':96}
H='tag form matched'
WIDTH={'short':log(86/76)/log(600.),'long':log(169/152)/log(600.)}
WIDTH['other']=1.-sum(WIDTH.values())
def f(d,k):return np.array([n(t,k)for t in d])
def close(a,b,r=2.e-6):assert abs(a-b)<r,(a,b)
def validate(tags):
    data=[];steps=[];seen=set()
    for tag in tags:
        for stem in ('end','steps'):
            files=sorted((L/tag).glob(stem+'_*.csv'))
            assert len(files)==TASKS[tag],(tag,stem,len(files))
            for path in files:
                g=rd(path);r=g[0]
                assert all(t['tag']==tag and t['stem']==r['stem'] for t in g)
                assert r['stem']==path.stem[len(stem)+1:]
                if stem=='steps':
                    assert all(0.<=n(t,'accept')<=1. for t in g)
                    close(sum(f(g,'delta')),1.);close(n(g[-1],'beta'),1.)
                    close(sum(f(g,'step')),n(g[-1],'gain'))
                    assert n(g[-1],'parent')<=n(g[-1],'unique')+1.e-4
                    steps.append(g[-1]);continue
                assert r['seed']not in seen
                seen.add(r['seed'])
                close(n(r,'width'),WIDTH[r['band']])
                unique(g,'method model')
                assert len(g)==(14 if r['matched']=='1'else 18)
                assert all(n(t,'guard05')>=5. and n(t,'N')==4096 for t in g)
                for t in g:
                    close(n(t,'endpoint')+n(t,'host'),n(t,'ln'))
                    if t['band']!='other':close(n(t,'p80'if t['band']=='short'else 'p161'),1.)
                for k,b in dict(test=2.e-6,quad=2.e-4,plates=1.e-5,check=1.e-5,mirror=1.e-8).items():check(g,k,b)
                data+=g
    z=by(data,H+' band rep')
    for t in steps:
        d=z[tuple(t[k]for k in (H+' band rep').split())]
        close(n(t,'gain'),max(n(r,'host')for r in d if r['side']=='1')-max(n(r,'host')for r in d if r['side']=='0'))
    return data,steps
def prob(v):
    return np.exp(v-logsumexp(v))
def groupstats(d):
    assert len(d)in (4,12)
    x=f(d,'ln')
    w=prob(x)
    q=dict(ln=logsumexp(x)-log(4.),tail=max(w),post=1./sum(w*w/f(d,'post_ess')),
           peak=max(w*f(d,'peak')),parents=1./sum(w*w/f(d,'parent_ess')),top=max(w*f(d,'parent_max')))
    for k in ('p80','p161','p215','ordered','cap'):q[k]=w@f(d,k)
    r=np.array([logsumexp([n(y,'ln')for y in d if int(y['rep'])==j])for j in range(4)])
    q.update(rep=max(prob(r)),sd=np.std(r,ddof=1),range=np.ptp(r),err=np.std(r,ddof=1)/2.)
    return q,r
def reduce(data):
    ratios=[];breaks=[];summaries=[];replicates=[]
    for label,g in grouped(data,H+' method'):
        z={};t={}
        for m,q in grouped(g,'model'):
            k=m['model']
            a,b=groupstats(q)
            z[k]=a;t[k]=b
            summaries.append(dict(**label,model=k,**a))
            for lab,u in grouped(q,'band'):
                v,h=groupstats(u)
                for x in ('planet50','pA50','amp50','F50','mass50','Po50','guard50'):
                    v[x]=np.median(f(u,x))
                v['contribution']=exp(v['ln']-a['ln'])
                breaks.append(dict(**label,model=k,**lab,**v))
        trials=[('A0','A','null')]
        if 'B'in z:trials+=[('B0','B','null'),('BA','B','A')]
        if 'both'in z:trials+=[('bothA','both','A')]
        r=dict(**label)
        for j,b,c in trials:
            s=z[b]['ln']-z[c]['ln'];v=t[b]-t[c]
            e=np.std(v,ddof=1)/2.
            # Delete the same independent replicate in numerator and denominator.
            loo=np.array([logsumexp(np.delete(t[b],i))-logsumexp(np.delete(t[c],i))for i in range(4)])
            m=np.sqrt(.75*sum((loo-loo.mean())**2))
            values=dict(ln=s,BF=exp(s),se=e,jack=m,range=np.ptp(v),least=min(v),largest=max(v),delete=max(abs(loo-s)))
            values['flag']=int(max(e,m)>.12 or max(z[k]['rep']for k in (b,c))>.43 or
              min(z[k]['parents']for k in (b,c))<100 or max(z[k]['top']for k in (b,c))>.05)
            r.update({k+'_'+j:u for k,u in values.items()})
            for i,t0 in enumerate(v):
                replicates.append(dict(**label,contrast=j,rep=i,ln=t0,BF=exp(t0),delete=loo[i],full=s))
        for k in ('p80','p161','p215','cap','ordered','post','parents','top'):
            r[k]=z['A'][k]
        r['primary']=int((g[0]['tilt']=='1')==(label['method']in ('K','broadK')))
        ratios.append(r)
    return ratios,breaks,summaries,replicates
def mass_order(g):
    subset=[r for r in g if r['form'] in ('commonangles','commonanglesordered')]
    def named(d,k):return next(r for r in d if r['form']==k)
    # Subsets below use the runs targeted at that type of integral.
    out=[]
    for tag,data in [('unweighted',[r for r in subset if r['tag']=='pathSignal']),
                     ('tilted',[r for r in subset if r['tag']in ('pathFluxFree','pathFluxOrdered')])]:
        for lab,q in grouped(data,'matched method model'):
            a=named(q,'commonangles');b=named(q,'commonanglesordered')
            r=b['ln']-a['ln']+log(.46/.81)
            out.append(dict(treatment=tag,**lab,prob=exp(r),ln=r,mc=np.hypot(b['err'],a['err']),
                          empirical=a['ordered'],separate_mass_prior=.46/.81,post=a['post'],restricted=b['post']))
    return out
def run(tags):
    d,s=validate(tags)
    a,b,c,e=reduce(d)
    y=mass_order(c)
    output('bridge_steps',s);output('bridge_models',c);output('bridge_bands',b)
    output('bridge_replicates',e);output('bridge_ratio',a);output('bridge_order',y)
if __name__=='__main__':run(list(TASKS)[:3]if '--part'in sys.argv else list(TASKS))
