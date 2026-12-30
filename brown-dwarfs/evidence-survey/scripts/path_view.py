"""Independent estimates of additional motion and sky covariance changes."""
from curvature_view import *
def temper_qa(g,term='Z'):
    assert len(g)==len(set(r['seed']for r in g))
    q=dict(runs=len(g),draws=int(sum(floats(g,'N'))),sweeps=g[0]['sweeps'],Z=avg(g,term),
           sd=rms(g,term),span=spread(g,term),low=min(floats(g,term)),high=max(floats(g,term)),
           min_acc=min(floats(g,'min_acc')),parents=int(min(floats(g,'parents'))),
           ess_anchor=min(floats(g,'ess_anchor')),qr=max(floats(g,'qr')),gap=max(floats(g,'gap')))
    q['peak_rep']=exp(q['high']-q['Z'])/len(g)
    q['warning']=int(q['runs']<4 or q['min_acc']<.10 or q['sd']>.25 or q['span']>.8 or q['peak_rep']>.5 or q['parents']<100 or q['ess_anchor']<200)
    assert max(q['qr'],q['gap'])<2.e-5
    return q
def plus(g,k,v='Z'):
    return logavg([float(r[k])+float(r[v])for r in g])-avg(g,v)
def refresh(d,partial=False):
    src=stack(prefix+'change[37]/fit*csv')
    rows=[]
    for label,g in labels(src,'key frame dest rv'):
        key,m,source,frame=[label[k]for k in ('key','rv','frame','dest')]
        origin=d[key,source,m]
        target=d.get((key,frame,m))
        r=dict(**label,**temper_qa(g),origin_logZ=origin['log_joint'],source_flag=origin['warning'])
        stats(r,g,'origin0 destination0 acc nH')
        assert abs(r['origin0']-origin['unperturbed'])<1.e-4
        r.update(logZ=r['origin_logZ']+r['Z'],A_null=origin['A_null']+avg(g,'gain'))
        if target:
            assert abs(r['destination0']-target['unperturbed'])<1.e-4
            r.update(first=target['log_joint'],first_flag=target['warning'],difference=r['logZ']-target['log_joint'])
        quant(r,g,'ja jb pi m P e K alpha east north A B')
        for band in ['short','wide']:
            r['lnB_'+band]=plus(g,'add_'+band)
            r['sd_'+band]=rms(g,'add_'+band)
            r['ess_'+band]=min(floats(g,'ess_'+band))
        rows.append(r)
    if not partial:assert len(src)==132 and len(rows)==22
    summary('bright_adjusted',rows)
def post(d,partial=False):
    src=stack(prefix+'bridged/fit_*csv')+stack(prefix+'bridged35/fit_*csv')
    direct=read('results/bright_inner.csv')
    rows=[];lookup={};out=[]
    for label,g in labels(src,'key rv frame band law'):
        key,m,frame,band,law=[label[k] for k in ('key','rv','frame','band','law')]
        q=temper_qa(g)
        base=d.get((key,frame,m))
        r=dict(**label,**q,base_warning=base['warning']if base else 0,
              add_B=plus(g,'add_B'),B_sd=rms(g,'add_B'),B_min=min(floats(g,'add_B')),B_max=max(floats(g,'add_B')),
              B_ess=min(floats(g,'B_ess')),B_peak=max(floats(g,'B_peak')),parity=max(floats(g,'parity')),
              vel=max(floats(g,'velocity')),err=max(floats(g,'rule')))
        assert r['parity']<1.e-9 and r['err']<2.e-5 and r['vel']<.001
        r['B_issue']=int(r['B_sd']>.04 or r['B_ess']<200 or r['B_peak']>.02)
        r['logAB']=r['Z']+r['add_B']
        r['edge']=int(min(floats(g,'mode_fraction'))>.5)
        r['dominant_run_mode']=max(g,key=lambda t:float(t['Z']))['mode']
        r['mode_min']=min(floats(g,'mode'));r['mode_max']=max(floats(g,'mode'))
        stats(r,g,'admit mode_fraction admit_prior')
        if len(floats(g,'screen_Z'))==len(g):
            r.update(screen_Z=avg(g,'screen_Z'),screen_sd=rms(g,'screen_Z'),screen_B=plus(g,'screen_B','screen_Z'))
            r['screen_issue']=int(r['screen_sd']>.25 or min(float(t['N'])*min(float(t['admit']),float(t['admit_prior']))for t in g)<150)
        quant(r,g,'period K e massscale cos alpha ja jb m0 P0 e0')
        lookup[key,m,frame,band,law]=r
        rows.append(r)
    for p in rows:
        if p['law']!='planet':continue
        key,m,frame,band=[p[k]for k in ['key','rv','frame','band']]
        o=lookup.get((key,m,frame,band,'mirror'))
        if not o:continue
        v=dict(key=key,rv=m,frame=frame,band=band,mass_prior='Maxwell' if key in ('w14','w20','w25','w27','w32')else 'logarithmic',
             lnA=p['Z'],A_sd=p['sd'],A_warning=max(p['warning'],p['base_warning']),lnAB=p['logAB'],lnB_if_A=p['add_B'],
             B_if_A=exp(p['add_B']),paired_sd=p['B_sd'],paired_min=p['B_min'],paired_max=p['B_max'],paired_warning=p['B_issue'],
             lnA_same=o['Z'],same_sd=o['sd'],same_warning=max(o['warning'],o['base_warning']),lnA_cut=p.get('screen_Z',''),
             lnB_if_A_cut=p.get('screen_B',''),cut_warning=p.get('screen_issue',1),admit=p['admit'],admit_prior=p['admit_prior'])
        part=[q for q in direct if (q['key'],q['model'],q['frame'],q['band'])==(key,m,frame,band) and q['light']in ('','1.0')and q.get('timing','')in ('','random'if key in ('w20','w27')and m!='noS'else 'fixed')]
        if len(part)==1:
            z=part[0]
            v.update(lnB=z['logB'],B_warning=z['B_flag'],B_over_same=float(z['logB'])-o['Z'],
                delta_B_if_A=p['add_B']-float(z['logAB_A']),delta_A=p['Z']-float(z['logA']),
                delta_same=o['Z']-float(z['mirror']),prior_direct_flag=z['A_flag'])
        out.append(v)
    if not partial:assert len(src)==384 and len(rows)==2*len(out)
    summary('bright_path_terms',rows);summary('bright_paths',out)
if __name__=='__main__':
    import sys
    d=fitall();partial='--part'in sys.argv
    post(d,partial)
    if '--post'not in sys.argv:refresh(d,partial)
