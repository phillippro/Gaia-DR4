"""Evidence and numerical resolution for the complete position maps.
The table keeps the directly measured BAR estimates. It uses the A -> AB
path for a host-marginalized satellite ratio and reports the discrepancy
between the two routes to AB; no tight path constraint is imposed.
"""
from robust_summary import *
import numpy as np
def checks():
    tab=stack('gravity/astrometry/tile_*.csv')
    summary('map_grid',tab)
    out=[]
    for (k,c),rs in sorted(group(stack('tables/mapcheck*.csv'),'key case').items()):
        assert len(rs)==288
        out.append(dict(key=k,case=c,n=len(rs),dim=rs[0]['shift'],max_jac=max(floats(rs,'jac')),
            max_error=max(floats(rs,'error')),max_interp=max(floats(rs,'interp'))))
    summary('map_validation',out)
def combine():
    board=stack('tables/smap_odds*.csv')
    post=stack('tables/smap_post*.csv')
    fields=stack('tables/smap_fields*.csv')
    links=[];paths=[];points=[];par=[];tot=[];labels={'01':'A0','02':'B0','13':'AB_A','23':'AB_B','14':'AA_A'}
    for fields0,t in sorted(group(board,'key case hd').items()):
        core=dict(zip('key case hd'.split(),fields0))
        ready=group(t,'rep')
        if len(ready)<3:continue
        assert len(ready)==len({r['rep'] for r in t})
        for (a,b),g in sorted(group(t,'small large').items()):
            assert len(g)==len(ready)
            d=dict(**core,small=a,large=b,link=labels[a+b],runs=len(g))
            join(d,g,'nested bridge overlap split_error')
            d.update(BF=exp(d['bridge_mid']),BF_lo=exp(d['bridge_lo']),BF_hi=exp(d['bridge_hi']))
            links.append(d)
        temp=[]
        for (i,),g in ready.items():
            w={a['small']+a['large']:float(a['bridge']) for a in g}
            assert set(w)==set(labels)
            z=[0.,w['01'],w['02'],w['01']+w['13'],w['01']+w['14']]
            u=dict(**core,rep=i,overlap=min(floats(g,'overlap')),split=max(floats(g,'split_error')),
               closure=z[3]-z[2]-w['23'],**gaps(dict(enumerate(z))))
            temp.append(u);paths.append(u)
        d=dict(**core,n=len(ready),min_overlap=min(floats(temp,'overlap')),closure=max(abs(v) for v in floats(temp,'closure')))
        for col in temp[0]:
            if col.startswith('ln_') or col.startswith('BF_'):
                f=floats(temp,col)
                d[col]=median(f)
                if col.startswith('BF_'):d[col+'_lo']=min(f);d[col+'_hi']=max(f)
        d['B0_clear']=int(min(r['overlap_lo'] for r in links if r['key']==core['key'] and r['case']==core['case'] and r['link']=='B0')>.10
                          and d['BF_B0_hi']/d['BF_B0_lo']<1.5)
        tot.append(d)
        for src,id0,out in [(post,'j',par),(fields,'j night',points)]:
            this=[r for r in src if all(r[k]==w for k,w in core.items())]
            for x,g in sorted(group(this,id0).items()):
                assert len(g)==len(ready)
                item=dict(**core,**dict(zip(id0.split(),x)),n_runs=len(g))
                for key in g[0]:
                    if key in item or key in ('rep','seed','wall','n','ncall'):continue
                    v=floats(g,key)
                    if not v:continue
                    item[key]=median(v)
                    if key in ['noise50','annual50','p_outlier','logpredictive','ess_leave','logz','B0_p50','B0_m50']:
                        item[key+'_lo']=min(v);item[key+'_hi']=max(v)
                out.append(item)
    for key,t in [('map_links',links),('map_routes',paths),('map_orbits',par),('map_nights',points),('map_odds',tot)]:summary(key,t)
if __name__=='__main__':checks();combine()
