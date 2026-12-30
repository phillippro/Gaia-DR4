"""Typeset the prediction table directly from the withheld-visit calculations."""
from phot import *
LABELS=[('unrelated','Flare with free onset'),('decay','Flare with recoil prior'),
        ('table_point','Published point-lens parameters'),('pspl','Point lens, refitted'),
        ('fspl','Point lens, uniform disk'),('thin_pi','Thin disk with parallax'),
        ('binary','Binary lens'),('wide_binary','Binary lens, wider priors')]
def pack():
    allp=[v for s in ['smooth_base','predictions_binary','predictions_wide_binary'] for v in rows(s+'.csv',RES)]
    tab={(r['name'],r['case']):r for r in allp}
    def val(key,k,case='nominal'):return float(tab[key,case][k])
    def diff(a,k,case='nominal'):
        return val('unrelated',k,case)-val(a,k,case)
    values=rows('importance_scores.csv',RES)
    # Keep the training SMC estimates as diagnostics. Display the independent
    # density-ratio calculation for both binary prior ranges.
    for key,family in [('binary','base'),('wide_binary','wide')]:
        current=[v for v in values if v['family']==family]
        full=next(v for v in current if v['block']=='all')
        blocks=[float(v['logp']) for v in current if v['block']!='all']
        tab[key,'nominal']=dict(**{k:full[k] for k in ['median','q16','q84','tail','logp']},
                                t4_logp=full['logp4'],max_replica=max(blocks),min_replica=min(blocks))
        tab[key,'G50']=dict(logp=full['logp50'])
    vals=[];lines=[]
    for i,(key,label) in enumerate(LABELS):
        r=tab[key,'nominal']
        row=dict(name=key,label=label,**{k:val(key,k) for k in ['median','q16','q84','tail']},
              dlog=diff(key,'logp'),t4=diff(key,'t4_logp'),color=diff(key,'logp','G50'),
              low=val('unrelated','logp')-val(key,'max_replica'),high=val('unrelated','logp')-val(key,'min_replica'))
        vals.append(row)
        tail=row['tail']
        if tail<.001:
            power=int(np.floor(np.log10(tail)))
            p=r'$%.1f\times10^{%d}$'%(tail*10**(-power),power)
        else:p='$%.3f$'%tail
        fmt='$%.1f$' if 'binary' in key else '$%.2f$'
        scores=[fmt%row[k] for k in ('dlog','t4','color')]
        med='$%.1f$'%row['median']
        interval='$%.1f$--$%.1f$'%(row['q16'],row['q84'])
        lines.append(' & '.join([label,med,interval,p]+scores))
    write('forecasts.csv',vals)
    (ROOT/'manuscript'/'forecasts.tex').write_text((' '+chr(92)*2+'\n').join(lines)+'\n')
    other=rows('smooth_stress.csv',RES)+rows('stress_binary.csv',RES)+rows('stress_wide_binary.csv',RES)
    stress=[]
    for scene in dict.fromkeys(r['dataset'] for r in other):
        d={r['name']:r for r in other if r['dataset']==scene}
        for k in ['pspl','decay','binary','wide_binary']:
            m=d[k];u=d['unrelated']
            stress.append(dict(case=scene,name=k,delta=float(u['logp'])-float(m['logp']),
                  d_t4=float(u['t4_logp'])-float(m['t4_logp']),tail=m['tail'],
                  ess_cond=m['ess_train'],ess_post=m['ess_joint'],range_nats=float(m['max_replica'])-float(m['min_replica'])))
    write('sensitivity.csv',stress)
if __name__=='__main__':pack()
