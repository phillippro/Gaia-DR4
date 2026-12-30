"""What changes when the Gaia scans of A are replaced by a summary?
Refit 0, A, B, AB and AA independently. Consider ratios of model odds
within data sets, never ratios of densities in spaces of different size.
"""
from robust_summary import *
from statistics import mean
target='HK_source_1_B_0'
labels={'01':'A0','02':'B0','13':'AB_A','23':'AB_B','14':'AA_A'}
models=('A0','B0','AB_A','mixed','BA','AA0','AB_AA','AB_B','AA_A')
def triples(tab):
    q=group(tab,'j')
    assert len(q)==5 and len(tab)==5
    return [q[str(j),][0]for j in range(5)]
def run(part):
    base=('partial_'if part else '')+'compressed_orbits'
    fit=group(stack('tables/compress_fit_summary_archive206_adapt_*csv'),'mode rep')
    allfits=group(stack('tables/compress_orbit_summary_archive206_adapt_*csv'),'mode rep')
    post=group(stack('tables/compress_post*csv'),'mode rep')
    nights=group(stack('tables/compress_fields*csv'),'mode rep')
    vel=group(stack('tables/cspec_*.csv'),'mode rep')
    odds=group(stack('tables/compress_odds_*csv'),'mode rep')
    ent=[];dims=[];ph=[];sky=[];stability=[]
    for (mode,rep),bag in sorted(odds.items()):
        k=mode,rep
        if part and k not in vel:continue
        q=triples([dict(fit[k][0],j='0')]+allfits[k]);z=triples(post[k])
        assert all(a['seed']==b['seed'] and abs(float(a['lnZ'])-float(b['logz']))<1.e-6 for a,b in zip(q,z))
        assert all(float(a['posterior_check'])<1.e-5 for a in q)
        assert len(nights[k])==110
        t={r['small']+r['large']:r for r in bag};assert set(t)==set(labels)
        for name,r in t.items():
            assert abs(float(r['nested'])-float(z[int(name[1])]['logz'])+float(z[int(name[0])]['logz']))<1.e-6
            stability.append(dict(r,edge=labels[name]))
        a,b,c,d,e=[float(t[j]['bridge'])for j in ('01','02','13','23','14')]
        for row in q:dims.append(row)
        for (tag,),g in sorted(group(vel[k],'label').items()):
            cs=triples(g);v=list(map(float,[r['logchange']for r in cs]))
            assert all(w['seed']==j['seed']for w,j in zip(cs,q))
            assert max(floats(cs,'old_err'))<1.e-5 and max(floats(cs,'quad'))<.001
            if tag=='sky':assert all(x==0. for x in v)
            shift=[0.,a,b,a+c,a+e]
            y=dict(enumerate(x+l for l,x in zip(v,shift)))
            score=gaps(y)
            lnab=d+v[3]-v[2]
            ref=dict(mode=mode,rep=rep,label=tag,keep=q[0]['keep'],default=int(tag==target))
            row=dict(**ref,**score,ln_AB_B=lnab,BF_AB_B=exp(lnab),ln_AA_A=y[4]-y[1],BF_AA_A=exp(y[4]-y[1]),
                     closure=a+c-b-d,other_AB_A=exp(y[2]+lnab-y[1]),
                     overlap=min(floats(bag,'overlap')),max_split=max(floats(bag,'split_error')),
                     ess=min(floats(cs,'ess')),peak=max(floats(cs,'peak')))
            assert abs(row['ln_AB_A']-log(row['other_AB_A'])-row['closure'])<1.e-6
            ent.append(row)
            if tag in (target,'sky'):
                for j in (2,3):
                    ph.append(dict(**ref,j=j,**{u:cs[j][u]for u in cs[j]if u.startswith('B_')}))
        sky.extend(nights[k])
    if not part:assert len(odds)==15 and len(ent)==90
    allr=[];overview=[];fields=[];summ=[]
    for (mode,tag),g in sorted(group(ent,'mode label').items()):
        if not part:assert len(g)==3
        a=dict(mode=mode,label=tag,n=len(g),keep=g[0]['keep'],default=g[0]['default'])
        a.update(max_closure=max(map(abs,floats(g,'closure'))),min_ess=min(floats(g,'ess')),
           min_overlap=min(floats(g,'overlap')),split=max(floats(g,'max_split')),peak=max(floats(g,'peak')))
        for j in models:
            x='BF_'+j
            join(a,g,x)
            a[j]=a[x+'_mid']
            a['span_'+j]=log(a[x+'_hi']/a[x+'_lo'])
        a.update(satellite_warn=int(len(g)<3 or max(a['span_B0'],a['span_AB_A'])>.32 or a['min_ess']<100 or
                 a['min_overlap']<.1 or a['split']>.1 or a['peak']>.05))
        a['stellar_warn']=int(a['satellite_warn'] or max(a['span_A0'],a['span_AB_B'],a['span_AA0'])>.32 or a['max_closure']>.32)
        allr.append(a)
    q=group(allr,'mode label')
    for a in allr:
        if a['label']not in ('sky',target):continue
        ref,=q['raw',a['label']]
        row=dict(mode=a['mode'],label=a['label'],keep=a['keep'],warn_A=a['stellar_warn'],warn_B=a['satellite_warn'])
        for j in models:
            row[j]=a[j];row[j+'_gain']=ref[j]/a[j]
            row[j+'_gain_lo']=ref['BF_'+j+'_lo']/a['BF_'+j+'_hi']
            row[j+'_gain_hi']=ref['BF_'+j+'_hi']/a['BF_'+j+'_lo']
        overview.append(row)
    for k,g in sorted(group(sky,'mode j night').items()):
        a=dict(zip('mode j night'.split(),k))
        join(a,g,'p_outlier p_off logpredictive ess_leave E50 N50')
        fields.append(a)
    for k,g in sorted(group(dims,'mode j').items()):
        a=dict(zip('mode j'.split(),k));a['n']=len(g)
        join(a,g,'lnZ err effective posterior_check MB50 plx50 MA50 attitude50')
        summ.append(a)
    for name,rows in [('_links',stability),('_post',ph),('_nights',fields),('_fits',summ),
                 ('_runs',ent),('_summary',allr),('',overview)]:summary(base+name,rows)
if __name__=='__main__':run('--part' in sys.argv)

