"""USco 1610. Keep signal localization, discovery tests and simulated power separate."""
from robust_summary import *
from statistics import mean,stdev
K='cold/upper/';B=K+'boxes/';L=K+'pixels/'
def vals(g,names):return {k:sum(floats(g,k))for k in names.split()}
def label(col,key):return dict(zip(col.split(),key))
def prepare():
    i=read(K+'overlap.csv')[0];assert int(i['overlap'])==int(i['errs'])==335368
    i.update({'T_'+k:v for k,v in read(K+'tess.csv')[0].items()if k not in ('file','url','sha256','sector_url')})
    summary('usco_pixels',[i])
    p=stack(L+'psf*.csv');assert len(p)==6
    summary('usco_prf',p)
    d=stack(L+'diff*.csv');assert len(d)==21*9
    summary('usco_difference',d)
    y=stack(L+'map_*.csv');assert len(y)==21
    summary('usco_images',y)
    cal=stack(L+'cal_*.csv')
    assert len(cal)==7*22*4
    summary('usco_attenuation',cal)
    summary('usco_anomaly',stack(L+'events*.csv'))
    summary('usco_controls',stack(L+'guard*.csv'))
    g=stack(K+'periods/period*.csv')
    assert len(set(r['key']for r in g))==18
    assert all(int(r['trials'])==(1023 if r['window']=='search'else 8191)for r in g)
    summary('usco_periods',g)
    q=read(K+'pixels/rotation.csv')
    summary('usco_apertures',q)
def obs():
    a=stack(B+'scan*.csv');assert len(a)==81*40
    assert max(floats(a,'error'))<1.e-6
    g=[r for r in a if r['rank']=='1']
    n=[r for r in stack(B+'null*.csv')if r['tag']!='test2']
    u={}
    for row in g:
        row['normalized']=float(row['score'])/float(row['scatter'])
        key=tuple(row[k]for k in ('mode','channel','filter','step','sign'))
        assert key not in u;u[key]=row
    summary('usco_boxes',g)
    out=[]
    for key,h in group(n,'mode channel filter scheme tag').items():
        a0=label('mode channel filter scheme tag',key)
        v=u[key[:3]+('1','1')];b=u[key[:3]+('1','-1')]
        assert len(h)==len(set((q['seed'],q['draw'])for q in h))
        assert len(h)==dict(flips=3072,other=1024,filter=1024,long=1024,detrend=1280)[a0['tag']]
        y=sorted(floats(h,'normal'));N=len(y)
        rank=int((N+1)*.99+.999999)
        tail=lambda d:sum(k>=d for k in y)
        pr=lambda d:(1.+tail(d))/(N+1.)
        a0.update(n=N,above=tail(v['normalized']),p=pr(v['normalized']),period=v['P'],duration=v['duration'],
            depth=v['depth'],power=v['normalized'],opposite=b['normalized'],other=b['P'],oppP=pr(b['normalized']),
            day=v['epoch'],ntr=v['ntrans'],nloss=v['nloss'],maxShare=v['dom'],cut=y[rank-1],
            median=median(y),min=y[0],max=y[-1],check=max(floats(h,'error')))
        out.append(a0)
    assert len(out)==17,len(out)
    assert max(float(r['check'])for r in out)<1.e-6
    index={(r['mode'],r['filter'],r['scheme']):r for r in out}
    for v in stack(B+'tables/threshold*.csv'):
        r=index[v['mode'],v['flt'],v['scheme']]
        assert r['n']==int(v['n']) and abs(r['cut']-float(v['cut']))<1.e-6 and r['above']==int(v['count'])
    summary('usco_nulls',out)
def inject():
    h=stack(B+'tables/summary*.csv')
    table=[];counts=defaultdict(int)
    c='tag mode rad flux k lo hi cond'
    for key,g in group(h,c).items():
        r=label(c,key)
        nrun=dict(primary=12,robust=4,light=4,fastgrid=10,fastcontrols=4,fastflux=4,fastsize=4)[r['tag']]
        assert len(g)==nrun==len(set(q['rep']for q in g))
        r.update(vals(g,'n n3 det exact secure alias'))
        n=r['n']
        assert 0<=r['secure']<=r['exact']<=r['det']<=n
        if key[-3:]==('0.45','15.0','all'):counts[key[0]]+=int(n)
        r.update(ideal=g[0]['ideal'],threshold=g[0]['cut'],Nrep=nrun,simRadius=float(r['k'])*float(r['rad']),
            meanLoss=sum(float(z['mChord'])*int(z['n'])for z in g)/n,meanD=sum(float(z['duration'])*int(z['n'])for z in g)/n,
            check=max(floats(g,'check')))
        for v in ('n3','det','exact','secure','alias'):
            r['p_'+v]=r[v]/n
            r['se_'+v]=stdev(float(q[v])/int(q['n'])for q in g)/sqrt(nrun)
        p=r['p_exact'];m=1.96**2
        a=(p+m/(2*n))/(1.+m/n);d=1.96*sqrt((p*(1.-p)+m/(4.*n))/n)/(1.+m/n)
        r.update(binomialLow=max(0.,a-d),binomialHigh=min(1.,a+d))
        table.append(r)
    assert counts=={k:n*256 for k,n in dict(primary=72,robust=32,light=32,fastgrid=60,fastcontrols=48,fastsize=32,fastflux=40).items()},counts
    summary('usco_transits',table)
    print('Trials',sum(counts.values()))
if __name__=='__main__':prepare();obs();inject()
