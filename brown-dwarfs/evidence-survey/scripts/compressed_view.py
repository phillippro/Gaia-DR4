"""Use within-data Bayes factors. Each Gaia resolution is a different
experiment. Changes in log Z across dimensions include arbitrary constants.
Compare the Bayes factors to measure information from the discarded data."""
from matched_view import *
def check(part):
    rows=[]
    for host in ('mac','pi'):
        r=read('tables/compress_verify_'+host+'.csv')
        assert len(r)==len(group(r,'hd mode'))==60
        for v in r:
            assert int(v['n'])==20
            assert max(float(v[k])for k in ('chi','ld','match','full'))<1.e-5
            if v['mode'] not in ('early','onlyHip'):assert float(v['loss_check'])<1.e-7
            else:assert float(v['loss_check'])>1.e-4
            v.update(device=host)
        rows.extend(r)
    for k,v in group(rows,'hd mode').items():
        assert len(v)==2
        for name in ['keep','N','hip','dr2','dr3','blocks']:assert v[0][name]==v[1][name]
    R=stack('tables/compress_fit_summary_*csv')
    tags=group(R,'token mode rep')
    assert len(tags)==len(R) and (part or len(R)==90),len(R)
    assert max(floats(R,'posterior_check'))<.0002
    assert all(r['keep']==r['N'] for r in R if r['mode']=='raw')
    summary('compressed_tests',rows);summary(('partial_' if part else '')+'compressed_null',R)
    return tags
def analyze(part):
    tags=check(part)
    prefix=('partial_' if part else '')+'compressed'
    a=[r for r in stack('tables/compress_marg*csv') if r['tag']!='smoke']
    assert max(floats(a,'match'))<1.e-5 and max(floats(a,'sky'))<1.e-5 and max(floats(a,'noise'))<1.e-5
    assert max(floats(a,'vel'))<.001 and max(abs(v-1.) for v in floats(a,'rate'))<.002
    assert len({(t['window'],t['seed'],t['method']) for t in a})==len(a)
    raw=[];agg=[]
    cols='key case hd tag interval window'
    for k,g in sorted(group(a,cols+' rep').items()):
        item=record(cols+' rep',k);tag=item['tag'];mode=tag.removesuffix('-cmp')
        token=item['key']+'.'+item['case']
        m,=tags[token,mode,item['rep']]
        y={r['method']:r for r in g}
        assert all(r['source']==m['seed'] for r in g)
        b={s:float(v['BF']) for s,v in y.items()}
        label=selected(item['hd'])
        t=dict(**item,mode=mode,retain=int(m['keep']),hip=int(m['hip']),ng=int(m['N']),source=m['seed'],n=int(g[0]['n']),
             mission2=int(m['dr2']),mission3=int(m['dr3']),MB=float(m['MB50']),attitude=float(m['attitude50']),
             B0=b['B'],A0=b['A'],BA=b['B']/b['A'],Araw=b['A_raw'],BAraw=b['B']/b['A_raw'],spec=label,
             B_ok=safe(y['B']),A_ok=safe(y['A']),raw_ok=safe(y['A_raw']),
             min_eff=min(float(y[u]['parent_ess']) for u in ('A','B')),
             largest=max(float(y[u]['parent_peak']) for u in ('A','B')),quad=float(g[0]['quad']))
        if label!='sky':
            s='@'+label
            t.update(A_vel=b['A'+s],B_vel=b['B'+s],BA_vel=b['B'+s]/b['A'+s],vel_ok=min(safe(y[h+s]) for h in 'AB'))
        for name in ['Gaia','Hip','scan','c','RV','scan_c','RV_c']:
            t['Bover_'+name]=b['B']/b['plus_'+name];t['ok_'+name]=safe(y['plus_'+name])
        if mode=='onlyHip':assert abs(t['Bover_Gaia']-1.)<1.e-6
        if mode=='onlyGaia':assert abs(t['Bover_Hip']-1.)<1.e-6
        if item['key']!='archive206':assert abs(t['Bover_c']-1.)<1.e-6
        raw.append(t)
    summary(prefix+'_runs',raw)
    for k,g in sorted(group(raw,cols).items()):
        if len(g)<3:
            assert part;continue
        assert len(g)==len(set(t['rep'] for t in g))==len(set(t['source'] for t in g))==3
        t=record(cols,k)
        for s in ['mode','spec','retain','hip','ng','mission2','mission3']:
            assert len(set(r[s] for r in g))==1
            t[s]=g[0][s]
        t['n']=sum(r['n'] for r in g)
        for s in 'B0 A0 BA Araw BAraw A_vel B_vel BA_vel MB attitude Bover_Gaia Bover_Hip Bover_scan Bover_RV Bover_c Bover_scan_c Bover_RV_c'.split():
            if s not in g[0]:continue
            join(t,g,s,dst=['lo','','hi'])
        t.update(min_eff=min(floats(g,'min_eff')),largest=max(floats(g,'largest')),quad=max(floats(g,'quad')))
        for h in 'AB':
            t['warn_'+h]=int(min(floats(g,h+'_ok'))<1 or log(t[h+'0_hi']/t[h+'0_lo'])>.32)
        t['warn']=max(t['warn_A'],t['warn_B'])
        if 'BA_vel' in t:
            t['warn_vel']=int(min(floats(g,'vel_ok'))<1 or log(t['BA_vel_hi']/t['BA_vel_lo'])>.32)
        agg.append(t)
    if not part:
        assert len(group(agg,'key mode'))==30
        assert len([r for r in agg if r['window']=='long'])==5
    summary(prefix,agg)
    controls=read('results/matched_summary.csv');contrast=[]
    for (key,case,window),g in sorted(group(agg,'key case window').items()):
        actual=[r for r in g if r['mode']=='raw']
        base=[r for r in controls if r['key']==key and r['case']==case and r['window']==window]
        if not actual and not base:continue
        if actual:
            ref,=actual
            actual0=dict(ref)
        else:
            x,=base
            actual0=dict(mode='independent',warn=int(x['caution']),warn_A=int(x['A_caution']),warn_B=int(x['B_caution']))
            for s in 'A0 B0 BA'.split():
                for src,dst in [('_mid',''),('_hi','_hi'),('_lo','_lo')]:actual0[s+dst]=float(x[s+src])
        for r in g:
            v=dict(key=key,case=case,hd=g[0]['hd'],window=window,mode=r['mode'],ref=actual0['mode'],
                  warn=max(actual0['warn'],r['warn']),warn_B=max(actual0['warn_B'],r['warn_B']),warn_A=max(actual0['warn_A'],r['warn_A']))
            for label in ['A0','B0','BA']:
                x=actual0[label]/r[label]
                v.update({label+'_full':actual0[label],label+'_reduced':r[label],label+'_gain':x,label+'_ln':log(x),
                          label+'_min':actual0[label+'_lo']/r[label+'_hi'],label+'_max':actual0[label+'_hi']/r[label+'_lo']})
            # A change of sampling, data set or covariance is a sensitivity
            # test. Only a true projection gives a held-back data factor.
            v['conditional']=int(r['mode'] in ('series','single','curve','pitch','early'))
            contrast.append(v)
    summary(prefix+'_change',contrast)
if __name__=='__main__':analyze('--part' in sys.argv)
