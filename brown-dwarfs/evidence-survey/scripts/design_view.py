"""Generate calendar results. Keep selection fixed while varying the held-out simulations."""
from robust_summary import *
from scipy.special import logsumexp
def analyze():
    audits=stack('spectral/design_audit*.csv')
    refs=[r for r in read('results/cd_unique.csv') if r['case']=='continue' and r['pA']=='0.5' and r['n_law']=='7']
    check=[]
    for (name,),g in group(audits,'tag').items():
        key,=[x for x in refs if x['data']==name]
        z={}
        for (h,),a in group(g,'hypothesis').items():
            assert set(x['rep'] for x in a)==set('0123')
            u=[];ess=[];maxwt=[]
            for (r,),b in group(a,'rep').items():
                assert sum(floats(b,'n'))==4096 and max(floats(b,'error'))<3.e-6
                u.append(float(b[0]['group_L']))
                ess.append(1./sum(float(x['weight'])**2/float(x['ess']) for x in b))
                maxwt.append(max(float(x['weight'])*float(x['wmax']) for x in b))
            z[h]=logsumexp(u)-log(4.)
            check.append(dict(data=name,orbit=h,draws=16384,min_source_ess=min(ess),max_draw=max(maxwt),max_check=max(floats(a,'error')),L=z[h]))
        assert abs(z['B']-z['none']-float(key['ln24']))<1.e-6
        for family in ['peak','alias']:
            assert abs(exp(z[family]-z['B'])-float(key[family+'_after']))<1.e-7
    assert len(check)==12
    summary('design_check',check)
    both()
    tail=stack('spectral/design_test2_*.csv')
    if tail:
        both('tail_',tail)
        summary('design_tail_levels',stack('spectral/design_lowtail_*csv'))
    ex=stack('spectral/design_density_*.csv')
    if ex:
        assert len(ex)==324 and max(floats(ex,'error'))<1.e-6
        both('density_',ex)
        summary('design_density_fits',ex)
    large=stack('spectral/design_repeat_*.csv')
    if large:
        audits=stack('spectral/design_more_*.csv')
        for k,g in group(audits,'tag hypothesis rep').items():
            assert sum(floats(g,'n'))==32768 and max(floats(g,'error'))<3.e-6
        assert len(group(audits,'tag hypothesis rep'))==24
        assert len(large)==108 and max(floats(large,'error'))<1.e-6
        idx='tag split comparison case reset formal sd'.split()
        key=lambda r:tuple(r[k] for k in idx)
        ref={key(r):r for r in ex};assert len(ref)==len(ex)
        assert len(set(map(key,large)))==len(large)
        delta=[]
        for r in large:
            z=ref[key(r)]
            assert all(r[k]==z[k] for k in 'dates images n nRV nSky plan'.split())
            a={k:r[k] for k in idx}
            for k in 'TP1 FP1 TP5 balanced AUC eff0 eff1 under50_0 under50_1'.split():
                a[k+'_small']=float(z[k]);a[k+'_large']=float(r[k]);a[k+'_diff']=float(r[k])-float(z[k])
            delta.append(a)
        summary('design_refine_fits',large)
        summary('design_refine_change',delta)
        both('refine_',large)
def both(prefix='',table=None):
    if table is None:table=stack('spectral/design_validation_*.csv')
    out=[];summ=[]
    for k,g in sorted(group(table,'formal sd case reset comparison').items()):
        assert len(g)==6 and len({(a['tag'],a['split']) for a in g})==6
        a={h:g[0][h] for h in 'dates images plan criterion nRV nSky formal sd rank case comparison reset'.split()}
        assert all(s['dates']==a['dates'] and s['images']==a['images'] for s in g)
        for b in g:
            assert int(b['n'])==(8192 if prefix in ('density_','refine_') else 49152)
        join(a,g,'AUC balanced FP0 TP0 FP1 TP1 FP5 TP5 FP_host0 FP_host1 TP_host0 TP_host1 ln_null ln_signal Pnull10 Psignal10 Pnull01 Psignal01 eff0 eff1 under50_0 under50_1 under10_0 under10_1')
        for (tag,),rows in group(g,'tag').items():
            for c in ['AUC','balanced','FP1','TP1','TP5']:
                a[c+'_'+tag]=median(floats(rows,c))
        out.append(a)
    summary('design_'+prefix+'power',out)
    selected=stack('spectral/design_selected_[345].csv' if prefix else 'spectral/design_selected_[012].csv');levels=stack('spectral/design_levels_*csv')
    from math import comb
    assert sum(int(row['count']) for row in levels if row['sigma']=='50.0' and row['criterion']=='combined')==sum(comb(15,n) for n in range(2,7))==9933
    if prefix in ('','tail_'):summary('design_'+prefix+'candidates',selected)
    if not prefix:summary('design_levels',levels)
    for (f,sd,case,reset),g in group(out,'formal sd case reset').items():
        assert len(g)==2
        a={k:g[0][k] for k in 'dates images plan criterion nRV nSky formal sd rank reset'.split()}
        for b in g:
            for col in ['FP1_hi','FP1_mid','TP1_lo','TP1_mid','TP1_hi','balanced_mid','AUC_mid','TP5_mid']:
                a[b['comparison']+'_'+col]=b[col]
        a['worst']=min(a['B_TP1_lo'],a['peak_TP1_lo'])
        summ.append(a)
    summary('design_'+prefix+'summary',summ)
if __name__=='__main__':analyze()
