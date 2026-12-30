"""HD 13724 diagnostics. Run on compact outputs, without the binary likelihood.

Keep each conditioning data set separate. Use bidirectional edge ratios when
both endpoints were fit, and expose nested-only as an independent check.
A deliberately narrow window chosen from the same data is a diagnostic.
"""
from robust_summary import *
import numpy as np
from itertools import product
from math import log10
bounds=[10.,130.,141.,144.,155.,300.,338.,354.,380.,860.,1000.]
bins=['0','1','c','3','4','5','d','y','8','z']
w={key:log(b/a)/log(100.) for key,a,b in zip(bins,bounds,bounds[1:])}
assert abs(sum(w.values())-1.)<1.e-14
def bykey(items,keys,prefer=None):
    out={}
    for row in items:
        k=tuple(row[z] for z in keys.split())
        if k in out:
            if not prefer:raise ValueError(k)
            if float(row[prefer])<float(out[k][prefer]):continue
            if float(row[prefer])==float(out[k][prefer]):
                for x in row.keys() & out[k].keys():
                    if row[x]!=out[k][x] and x not in ('seed','plan'):
                        raise ValueError((k,x,row[x],out[k][x]))
        out[k]=row
    return out
def logmean(a):
    return lse(a)-log(len(a))
def fitview():
    m=stack('tables/ssfit_*csv')
    assert len(set(x['seed'] for x in m))==len(m)
    lookup=bykey(m,'setting rep name')
    compact=stack('tables/sscompact_*csv')
    out=[]
    for row in m:
        r=row.copy()
        for a in compact:
            if all(a[q]==row[q] for q in ['setting','rep','name']):
                r.update({k:v for k,v in a.items() if k!='plan' and v!=''})
        s,p,t=[r[k] for k in ('setting','rep','name')]
        for lab,other in [('ref','n'),('low',t[:-1] or 'n')]:
            if lab=='low' and not t.endswith('b'):continue
            if (s,p,other) in lookup:
                b=lookup[s,p,other]
                r['ln_'+lab]=float(r['lnZ'])-float(b['lnZ'])
                r['joint_err_'+lab]=np.hypot(float(r['err']),float(b['err']))
        out.append(r)
    summary('hd13724_components',out)
    res=[]
    for (s,t),g in sorted(group(out,'setting name').items()):
        r=dict(setting=s,name=t,h=g[0]['h'],nr=len(g),nrv=g[0]['nrv'],nim=g[0]['nim'])
        join(r,g,'ln_ref ln_low lnZ err maxphys live')
        for k in ('A0p A0e A0K A0alpha A1p A1e A1K A1alpha Bp Be BK Bm Balpha '
                  'jHARPSpre jPFS1 i_floor i_offset mB e').split():
            join(r,g,k+'_50',(median,),('',))
        join(r,g,'A0_above80 A1_above80 ess')
        join(r,g,'separated gap3 gapHill50 cK50 cp50 cmatch dK50 dp50 dmatch cmsini50 dmsini50 withinHill')
        res.append(r)
    summary('hd13724_fits',res)
    return lookup
def separated_prior(power=0,N=32):
    # J = Pshort/Plong. Separation requires elong < 1-J^(2/3)(1+eshort).
    # The central mass is common. Integrate over log period and eshort,
    # including the correct CDF of elong. No implicit rejection fraction.
    x,t=np.polynomial.legendre.leggauss(N);x=(1+x)/2;t/=2.
    def p(a,b):return a*np.exp(x*log(b/a))
    A=(p(141.,144.)[:,None]/p(338.,354.)[None,:])**(2./3.)
    top=np.minimum(.8,1./A-1.)
    e=top[:,:,None]*x
    limit=np.clip(1.-A[:,:,None]*(1+e),0.,.8)
    def cdf(v):return (1.-(1.-v)**(power+1))/(1.-.2**(power+1))
    def pdf(v):return (power+1)*(1.-v)**power/(1.-.2**(power+1))
    return float(t@(((cdf(limit)*pdf(e))@t)*top)@t)
def priors(fits):
    pc=separated_prior(2);pu=separated_prior()
    assert max(abs(pc-separated_prior(2,64)),abs(pu-separated_prior(0,64)))<1.e-9
    rows=[]
    for (s,r,k),row in sorted(bykey(stack('tables/ssprior*csv'),'setting rep name','n').items()):
        assert float(row['conditional'])<1.e-5 and float(row['predict'])<1.e-5
        out=dict(row)
        if (s,r,'n') in fits:
            ln=float(fits[s,r,k]['lnZ'])-float(fits[s,r,'n']['lnZ'])
            out.update(ln_nested=ln)
        else:ln=None
        for lab,f in [('cold',1.),('trunc',1.),('separated',pu),('cold_sep',pc)]:
            prior=f if k in ('cd','cdb') else 1.
            num=float(row[lab])
            out[lab+'_prior']=prior
            if num>0.:
                gain=log(num/prior)
                out[lab+'_ln_update']=gain
                if ln is not None:out[lab+'_ln_nested']=ln+gain
        rows.append(out)
    summary('hd13724_priors',rows)
def edgeview(fits):
    rows=stack('tables/ssedge*csv')
    choose={}
    for z in rows:
        k=tuple(z[t] for t in ('setting','rep','num','den'))
        if k in choose and int(choose[k]['n'])>=int(z['n']):continue
        choose[k]=z
    pooled=[];pairs=[]
    for (s,rep,num,den),v in sorted(choose.items()):
        assert abs(float(v['nested'])-float(fits[s,rep,num]['lnZ'])+float(fits[s,rep,den]['lnZ']))<1.e-6
        pairs.append(dict(**v,min_ess=min(float(v['eff1']),float(v['eff2']))))
    summary('hd13724_bridges',pairs)
    for (s,n,d),g in sorted(group(pairs,'setting num den').items()):
        u=dict(setting=s,num=n,den=d,runs=len(g))
        join(u,g,'lnBC odds overlap nested min_ess sd discrepancy')
        u['replicate_range']=u['lnBC_hi']-u['lnBC_lo']
        u['diagnostic_only']=int(len(g)<2 or u['replicate_range']>.5 or u['min_ess_lo']<300. or u['sd_hi']>.2)
        if d in ('n','b') and n.rstrip('b') in w:
            u['bin_weight']=w[n.rstrip('b')]
            u['contribution']=exp(u['lnBC_mid'])*u['bin_weight']
        pooled.append(u)
    summary('hd13724_ratios',pooled)
    closures=[];wide=[]
    for (s,rep),g in sorted(group(pairs,'setting rep').items()):
        E={(x['num'],x['den']):float(x['lnBC']) for x in g}
        for name in ('cb','db','cd','cdb'):
            short=[name[:i]+name[i+1:] for i in range(len(name))]
            for i,a in enumerate(short):
                for b in short[i+1:]:
                    base=''.join(x for x in a if x in b) or 'n'
                    if all((name,x) in E and (x,base) in E for x in (a,b)):
                        v=E[name,a]+E[a,base];z=E[name,b]+E[b,base]
                        closures.append(dict(setting=s,rep=rep,from_model=base,via1=a,via2=b,to_model=name,
                                             path1=v,path2=z,error=v-z))
        for b in ['','b']:
            low=b or 'n'
            if not all((x+b,low) in E for x in w):continue
            a={x:w[x]*exp(E[x+b,low]) for x in w};r=sum(a.values())
            o=dict(setting=s,rep=rep,base=low,A_added=r)
            if b and ('b','n') in E and all((x,'n') in E for x in w):
                un=sum(w[x]*exp(E[x,'n']) for x in w);q=exp(E['b','n'])
                zz=sum(w[x]*exp(E[x,'n']+E[x+'b',x]) for x in w)
                o.update(A0=un,B0=q,AB0=q*r,AB0_alternate=zz,mixed=q*(1+r)/(1+un),
                         mixed_alternate=(q+zz)/(1+un),ln_error=log(q*r/zz))
            o.update({'P_'+k:j/r for k,j in a.items()})
            wide.append(o)
    summary('hd13724_closure',closures)
    summary('hd13724_full',wide)

def predictive(fits):
    rows=[]
    # Keep the larger draw count for each model. A partially written file
    # is never collected from a still-running task.
    latest={}
    for p in sorted(D.glob('tables/ssloo*csv')):
        key,n=p.stem.rsplit('_',1)
        if key not in latest or int(n)>latest[key][0]:latest[key]=(int(n),p)
    out=[u for _,p in latest.values() for u in read(p)]
    for (s,p,inst,kind,t,t1),g in sorted(group(out,'setting rep inst group first end').items()):
        d={k['name']:k for k in g}
        assert len(d)==len(g)
        for a,b in [('c','n'),('d','n'),('cd','d'),('cd','c'),('cd','n')]:
            if a not in d or b not in d:continue
            x,y=d[a],d[b]
            q=float(x['lp'])-float(y['lp'])
            z=float(fits[s,p,a]['lnZ'])-float(fits[s,p,b]['lnZ'])
            r=dict(setting=s,rep=p,inst=inst,kind=kind,start=t,end=t1,subject=a,reference=b,lp_change=q,
              ln_all=z,ln_left_out=z-q,usable=int(x['unreliable']==y['unreliable']=='0'),
              ess=min(float(x['ess']),float(y['ess'])),peak=max(float(x['largest']),float(y['largest'])))
            for k in ['predicted','residual','predictive_sd','deviation']:
                if k in x and x[k]!='':r[k]=x[k];r[k+'_ref']=y[k]
            rows.append(r)
    summary('hd13724_loo',rows)
    summary('hd13724_contamination',stack('tables/ssprob*csv'))
def contrast(fits):
    out=[]
    for (s,r,k),a in sorted(fits.items()):
        b='clean'+('+'+s.partition('+')[-1] if '+' in s else '')
        if s==b or (b,r,k) not in fits or (s,r,'n') not in fits or (b,r,'n') not in fits:continue
        if s.split('+')[0] not in ['act','year','both','old','wide'] and 'bad' not in s:continue
        def z(v,j):return float(fits[v,r,j]['lnZ'])
        assert all(fits[v,r,j]['nrv']==a['nrv'] and fits[v,r,j]['nim']==a['nim'] for v,j in product([s,b],[k,'n']))
        out.append(dict(setting=s,relative_to=b,rep=r,name=k,ln_nuisance=z(s,k)-z(b,k),
                        ln_ref=z(s,'n')-z(b,'n'),ln_shift=z(s,k)-z(b,k)-z(s,'n')+z(b,'n')))
    summary('hd13724_noise',out)
def scan_view():
    # These are circular profile checks at residual draws, not a period
    # prior integral. Monitor the best frequency, not its significance.
    a=stack('tables/ssscan*csv')
    assert max(floats(a,'maxerr'))<1.e-4
    parts={'specific':'instruments','alias':'aliases'}
    for k,name in parts.items():summary('hd13724_'+name,[q for q in a if q['subset']==k])
    b=[q for q in a if q['subset'] not in parts]
    summary('hd13724_periods',b)
    r=[]
    for (s,k,t),g in sorted(group(b,'setting name subset').items()):
        if t.startswith('peak') and int(t[4:])>3:continue
        item=dict(setting=s,model=k,selection=t,repeats=len(g),measurements=g[0]['measurements'])
        join(item,g,'period score amp fraction_top')
        r.append(item)
    summary('hd13724_scan',r)
def eccentricity_view():
    # The smaller interval is contained in the larger. For identical data
    # the ratio of posterior to prior occupancy equals its evidence ratio,
    # even for a nonseparable likelihood. Use only the stellar slots.
    items=stack('tables/ssfit_*csv')
    by=bykey(items,'setting rep name');pairs=[]
    for item in items:
        s,p,t=[item[k] for k in ['setting','rep','name']]
        n=item['h'].count('A')
        if 'X' not in s or n!=1:continue
        s0=s.replace('X','')
        if (s0,p,t) not in by:continue
        a=by[s0,p,t]
        assert item['nrv']==a['nrv'] and item['nim']==a['nim']
        if not item.get('A0_above80'):continue
        z=float(item['lnZ'])-float(a['lnZ'])
        prob=float(item['A0_above80'])
        if prob>=1.:continue
        gain=log(.80/.95)-log(1.-prob)
        pairs.append(dict(base=s0,variant=s,rep=p,name=t,p_above80=prob,prior_above80=1.-.8/.95,
                          ln_extension=gain,ln_nested=z,disagreement=z-gain,ess=item['ess']))
    summary('hd13724_eccentric',pairs)
if __name__=='__main__':
    fits=fitview()
    priors(fits)
    edgeview(fits)
    predictive(fits)
    contrast(fits)
    scan_view();eccentricity_view()

