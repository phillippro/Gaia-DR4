"""Predict AFOE from the separate archive series. Collapse all new
instrument parameters identically at the two ends of each bridge."""
from robust_summary import *
def logmean(x):return lse(x)-log(len(x))
def main():
    a=stack('paired/afoe_both_?.csv')
    assert len(a)==128
    by=group(a,'j rep omit slope')
    assert len(by)==len(a)
    assert all(float(r['check'])<1.e-4 and float(r.get('full_check') or 0)<1.e-4 for r in a)
    pred=[];odds=[]
    for (j,c,s),rows in group(a,'j omit slope').items():
        z=floats(rows,'ref_lnZ')
        # Each repeat is a full posterior for these data. Ratios of
        # arithmetic means of the two marginal likelihoods retain the
        # finite numerical uncertainty in each reference run.
        ln=lse([float(t['ln_pred'])+float(t['ref_lnZ']) for t in rows])-lse(z)
        d=dict(model=['0','A','B','AB'][int(j)],j=j,omit=int(c),slope=float(s),n=len(rows),
               ln_pred=ln,lo=min(floats(rows,'ln_pred')),hi=max(floats(rows,'ln_pred')),
               min_ess=min(floats(rows,'ess')),max_w=max(floats(rows,'maxw')),
               quad_err=max(floats(rows,'check')))
        for k in ('required16','required50','required84','predicted16','predicted50','predicted84',
                  'unexplained16','unexplained50','unexplained84','fixed_slope_se',
                  'posterior_mean_jitter','post_mean_slope'):
            d[k]=median(floats(rows,k))
        d['n_bar']=len(floats(rows,'bar'))
        if d['n_bar']>=2:
            d.update(bar=median(floats(rows,'bar')),overlap=min(floats(rows,'overlap')),
                left_ess=min(floats(rows,'left_ess')),right_ess=min(floats(rows,'right_ess')),
                spread=max(floats(rows,'bar'))-min(floats(rows,'bar')))
            d['flag_bar']=int(min(d['left_ess'],d['right_ess'])<100 or d['overlap']<.01 or d['spread']>.5)
        d['flag_forward']=int(d['min_ess']<100 or d['max_w']>.05 or d['hi']-d['lo']>.50)
        pred.append(d)
    for (c,s),rows in group(pred,'omit slope').items():
        d={r['model']:r for r in rows}
        for i,j in [('0','A'),('B','AB'),('0','B'),('A','AB')]:
            x,y=d[i],d[j]
            tag=j+i if i=='0' else j+'_'+i
            w=dict(omit=c,slope=s,edge=tag,ln_update=y['ln_pred']-x['ln_pred'],
                   flag_forward=max(x['flag_forward'],y['flag_forward']))
            w['update']=exp(w['ln_update'])
            if min(x['n_bar'],y['n_bar'])>=2:
                w.update(ln_bar=y['bar']-x['bar'],flag_bar=max(x['flag_bar'],y['flag_bar']))
                w['bar']=exp(w['ln_bar']);w['delta']=w['ln_bar']-w['ln_update']
            odds.append(w)
    summary('afoe_predictions',pred);summary('afoe_factor',odds)
if __name__=='__main__':main()
