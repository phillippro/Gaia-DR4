"""Calibration learned without the specified orbital waveform.
Conditional amplitude moments and prediction of the held directions.
"""
from robust_summary import *
def run(part):
    pre=('partial_' if part else '')+'cd_clock_protected'
    rows=stack('spectral/profiles/clock/protected/clock_*.csv')
    observed=group(read('results/cd_clock.csv'),'extraction held slopes')
    mock=group(read('results/cd_clock_injected.csv'),'tag extraction held')
    out=[];control=[];full=[];response=[]
    for k,g in sorted(group(rows,'extraction held tag mode').items()):
        groups=group(g,'m')
        order=sorted(int(j) for j, in groups)
        assert len(order)>=2
        q=[{r['label']:r for r in groups[str(n),]}for n in order]
        assert all(len(v)==3 for v in q)
        a,b=q[-2:]
        for lab in a:
            t=b[lab]
            er=max(abs(float(t[c])-float(a[lab][c]))for c in ('change','K1','sd1','jitter','even','odd'))
            if lab=='two':er2=max(abs(float(t[c])-float(a[lab][c]))for c in ('K2','sd2'))
            else:er2=0.
            assert er<.0002 and er2<.001
            for j in ['1','2'] if lab=='two' else ['1']:
                assert abs(float(t['sd'+j])**2-float(t['sd_noise'+j])**2-float(t['sd_shape'+j])**2)<1.e-5
            assert abs(float(t['ln_prior'])-float(t['ln_null'])-float(t['change']))<1.e-6
            t.update(stages=len(order),err=er,err2=er2)
            if t['mode']=='none' and lab in ('one','two'):
                if t['tag']:
                    other,=mock[t['tag'],t['extraction'],t['held']]
                else:
                    other,=observed[t['extraction'],t['held'],t['shape']]
                col='one' if lab=='one' else 'long'
                t.update(original_K=other['K_'+col],original_sd=other['sd_'+col],
                    shift=float(t['K1'])-float(other['K_'+col]),
                    check=abs(float(t['change'])-float(other['ln_'+lab])))
                assert t['check']<.00025,(k,t['check'])
            full.append(t)
        z=dict(zip('extraction held tag mode'.split(),k));z.update(rank=b['one']['rank'],orders=len(order))
        for dest,lab,j in [('one','one',1),('short','two',2),('long','two',1),('alone','short',1)]:
            for f in ('K','sd','sd_noise','sd_shape','neg'):z[f+'_'+dest]=b[lab][f+str(j)]
        for lab in ('one','two','short'):
            for col in ('change','odd','odd_sd','even','even_sd','jitter','jitter_sd'):
                z[col+'_'+lab]=b[lab][col]
        z['corr']=b['two']['rho']
        z['ln_two_one']=float(b['two']['change'])-float(b['one']['change'])
        z.update(err=max(float(v['err']) for v in b.values()),check=max(floats(list(b.values()),'check'),default=''))
        if not k[2]:out.append(z)
        else:control.append(z)
    for (key,),v in sorted(group(control,'extraction').items()):
        d={r['tag']:r for r in v}
        if not part:assert len(d)==25
        if 'zero' not in d:continue
        main,=[s for s in out if s['extraction']==key and s['held']=='all' and s['mode']=='none']
        for k in ('K_one','K_short','K_long','odd_one','change_one'):
            assert abs(float(main[k])-float(d['zero'][k]))<.001
        for tag in d:
            if not tag.startswith('p') or 'n'+tag[1:] not in d:continue
            z=dict(extraction=key,experiment=tag[1:])
            for k in ('K_one','K_short','K_long','sd_one','sd_short','odd_one','even_one','change_one'):
                a,b,c=map(lambda x:float(d[x][k]),['zero',tag,'n'+tag[1:]])
                z.update({k+'_base':a,k+'_pos':b,k+'_neg':c,k+'_change':.5*(b-c),k+'_bend':.5*(b+c)-a})
            response.append(z)
    if not part:assert (len(full),len(out),len(control),len(response))==(366,72,50,24)
    summary(pre+'_checks',full);summary(pre,out)
    summary(pre+'_inject',control);summary(pre+'_response',response)
if __name__=='__main__':run('--part' in sys.argv)
