"""Join geometry and validation of the newly fitted pairs on A."""
from pair_views import *
from math import log10,hypot
FROM='target method model train seed'
def single(s):assert len(s)==1;return s[0]
def center():
    sky=[];reference={};summary_skies=[];checks=[]
    near={r['key']:r for r in read('results/cold_neighbours.csv')}
    for tag,ng,nt in [('hAb',16,0),('hQ',8,0),('hStart',6,0),('hPart',20,706),('hShape',96,2952)]:
        q=rows(tag,'fit');z=rows(tag,'test')
        assert len(q)==ng and len(z)==nt
        assert all(int(v['status'])>0 for v in q)
        bound(q,'numeric',1.e-6);bound(q,'check',1.e-5);bound(q,'derivative',1.e-6)
        t=group(z,FROM)
        for r in q:
            key='w'+r['target'][1:]
            if r['sample']=='test':
                u=t.pop(tuple(r[k] for k in FROM.split()))
                assert len({e['tid']for e in u})==len(u)==int(r['visits'])
                assert sum(int(e['n'])for e in u)==int(r['n'])
                assert abs(sum(floats(u,'test_loss'))-float(r['loss']))<1.e-5
            sky.append(dict(key=key,**r))
            if r['train']!='full':continue
            assert (int(r['n']),int(r['visits']))==((867,112)if key=='w23'else(1837,241))
            if r['model']=='arc_drift_cell'and r['method']=='camera':
                if tag=='hAb':reference[key]=r
                elif tag=='hStart':
                    v=reference[key]
                    h=dict(key=key,seed=r['seed'])
                    for x in 'loss plx pmE pmN E N vE vN ratio'.split():h[x]=float(r[x])-float(v[x])
                    checks.append(h)
            if r['model']!='arc_drift_cell' or tag=='hStart':continue
            v=near[key];ratio=float(r['ratio'])
            s=['sep_mid','pa_mid','ratio','E','N','vE','vN','aE','aN','pmE','pmN','pm1E','pm1N','pm2E','pm2N','se_pmE','se_pmN','plx','se_plx']
            h=dict(key=key,method=r['method'],**{k:r[k]for k in s})
            mu=10.-5.*log10(float(r['plx']))
            h.update(dmag=-2.5*log10(ratio),boost=2.5*log10(1.+ratio),f2=ratio/(1.+ratio),
                     g1=v['g1'],g2=v['g2'],abs1=float(v['g1'])-mu,abs2=float(v['g2'])-mu,
                     catalog_sep=v['sep_mas'],catalog_pa=v['PA'],catalog_dp=v['delta_pi'],
                     catalog_dm=v['delta_g'],rate=hypot(float(r['vE']),float(r['vN'])))
            summary_skies.append(h)
        assert not t
    assert len(checks)==6 and len(summary_skies)==8
    summary('host_image',sky);summary('host_image_start',checks);summary('host_light',summary_skies)
    z=rows('hShape','test')
    out=[]
    for k,g in labels(z,'target train'):
        tables=group(g,'model')
        a={r['tid']:r for r in tables['arc_drift',]}
        for (model,),x in sorted(tables.items()):
            if model=='arc_drift':continue
            assert len(a)==len(x) and {r['tid']for r in x}==set(a)
            assert all(r['n']==a[r['tid']]['n']for r in x)
            v=[float(r['test_loss'])for r in x]
            b=[float(a[r['tid']]['test_loss'])for r in x]
            d=[c-d for c,d in zip(v,b)]
            out.append(dict(**k,model=model,n=len(x),nccd=sum(floats(x,'n')),loss=sum(v),moving=sum(b),
                    gain=sum(d),fraction=sum(d)/sum(v),wins=sum(y>0. for y in d),
                    low=min(d),median=median(d),high=max(d),without_best=sum(d)-max(d)))
    assert len(out)==36
    summary('host_shape',out)
    direct=rows('hDir','search');assert len(direct)==12
    bound(direct,'verify',1.e-5)
    for r in direct:
        assert float(r['bad'])==0. and int(r['status'])>0
        x=float(r['mass']);p=float(r['period']);e=float(r['ecc'])
        r['above_mass']=int(x>(1700. if r['code']=='h23'else 900.))
        r['above_period']=int(p>2000.);r['above_ecc']=int(e>.965)
        r['support']=int(not any([r['above_mass'],r['above_period'],r['above_ecc']]))
    summary('host_direct',direct)
if __name__=='__main__':center()
