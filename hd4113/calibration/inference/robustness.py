"""Reconcile refits with successful importance runs. Only publish checked results."""
import json, csv, argparse
from pathlib import Path
import numpy as np
from manuscript import chain, diagnostics, write, export, csvfile, interval, load, OUT, TABLES
from collections import OrderedDict

Q=['m_b','i_b','m_C','i_C','P_C','e_C','mutual']
STAGES=['p025','p16','median','p84','p975']
CORE=['extended','public','public_esa','extended_nohip','extended_nosp','extended_nogravity',
      'extended_old','extended_gate4','extended_gaia0','extended_gate4_gaia0','extended_nightly',
      'extended_fixed60','extended_fixed60_gaia0','extended_field','extended_field_gaia0','extended_gp','extended_rvt6','extended_gravity_wide']
EVKEY={'extended':'extended','extended_fixed60':'extended_fixed60','extended_gate4':'extended_gate4',
       'gate_noise':'gate_noise','formal_gaussian':'formal_gaussian','t4':'t4','t6':'t6','t10':'t10',
       'hip_orbit_1':'hip_orbit_1','hip_orbit_2':'hip_orbit_2','field_noise':'scatter_only','extended_field':'extended_field',
       'split_scale':'split_scale','split_bias':'split_bias'}
NOP=['robust','allflags']
def direct(name):
    s=chain(name)
    assert (OUT/'samples'/name/'complete').exists()
    d=s['diagnostics']
    stamp=diagnostics(s)
    assert stamp['min_tail']>400 and stamp['min_bulk']>400,name
    q={k:d[k]['q'] for k in Q}
    q.update(retro=s['probabilities']['retrograde'],C_lt90=s['probabilities']['C_lt90'],
             b_gt90=s['probabilities']['b_gt90'])
    return q

def valid(q):
    d=q['check']
    return d['ess']>=400 and d['max_weight']<.025 and d['max_chain']<.22

def series(mode='final'):
    fits=OrderedDict()
    cases=[]
    trialpath=lambda k:OUT/'samples'/k
    def readfit(key,k):
        if mode!='final' and not (trialpath(k)/'complete').exists():return
        q=direct(k)
        cases.append(k)
        fits[key]=(k,q)
    def prefer(key):
        original='extended_'+key
        own=original+'_own'
        if trialpath(own).exists():return own
        return original
    for name in CORE:
        readfit(name,prefer('gravity_wide') if name=='extended_gravity_wide' else name)
    for k,q in load(OUT/'extended_screen.json')['results'].items():
        if k in ['extended','gate4','fixed60','nightly','gravity_wide']+NOP:continue
        if valid(q):fits[k]=('extended',q)
    for k,q in load(OUT/'extended_noise.json').items():
        if k not in ['hip_orbit_1','hip_orbit_2','formal_gaussian','t4','t6','t10']:continue
        assert valid(q)
        fits[k]=('extended',q)
    a=load(OUT/'extended_gate_compare.json')['extra']
    assert valid(a)
    fits['gate_noise']=('extended_gate4',a)
    if (OUT/'gates'/'extended_transfer.json').exists():
        trans=load(OUT/'gates'/'extended_transfer.json')
        for name,key in [('field_noise','scatter_only'),('field_bias','calibrated'),('field_by_gate','by_gate')]:
            q=trans[key]
            if valid(q):fits[name]=('extended_gate4',q)
    elif mode=='final':raise AssertionError('Field transfer still pending')
    if (OUT/'gates/extended_split.json').exists():
        split=load(OUT/'gates/extended_split.json')
        for key in ['split_scale','split_bias']:
            q=split[key]
            assert valid(q)
            fits[key]=('extended_gate4',q)
    elif mode=='final':raise AssertionError('Rare gate transfer missing')
    if (OUT/'pair.json').exists():
        z=load(OUT/'pair.json')
        # Compare both directions. Select the better-overlapping proposal.
        for t in ('43','44'):
            valid_choices=[(k,w[t]) for k,w in z['tests'].items() if t in w and valid(w[t])]
            assert valid_choices
            key,q=max(valid_choices,key=lambda p:p[1]['check']['ess'])
            fits['transitout_'+t]=(key,q)
        csvfile('period23.csv',[{k:v for k,v in z['prediction'].items() if isinstance(v,(int,float))}
              |{'transit':t,'residual_uas':z['prediction']['O_minus_P_uas'][i],
                'sd_uas':z['prediction']['sd_pred_uas'][i],'z':z['prediction']['z'][i]}
              for i,t in enumerate([43,44])])
    elif mode=='final':raise AssertionError('Period check pending')
    z=load(OUT/'extended_rechecked.json')
    for k,q in z['results'].items():
        if k=='gravity_wide':continue
        if not valid(q):
            assert k in z['weak']
            if mode!='final' and (trialpath(prefer(k))/'summary.json').exists() and max(
                x['rhat'] for x in load(trialpath(prefer(k))/'summary.json')['diagnostics'].values())>=1.01:continue
            readfit(k,prefer(k))
        else:fits[k]=('extended',q)
    assert len(cases)==len(set(cases))
    return fits,cases


def wide(fits,keys):
    items=[]
    for name in keys:
        origin,q=fits[name]
        diag=q.get('check',{})
        if diag:
            assert valid(q),name
        out=dict(test=name,source=origin,method='importance' if diag else 'MCMC',
                 ess_weights=diag.get('ess',''),n_weights=diag.get('n',''),
                 max_weight=diag.get('max_weight',''),max_chain_weight=diag.get('max_chain',''),
                 p_retro=q['retro'],p_C_lt90=q['C_lt90'],p_b_gt90=q['b_gt90'])
        for k in Q:
            out.update({k+'_'+s:v for s,v in zip(STAGES,q[k])})
        items.append(out)
    return items


def tabulate(final):
    fits,cases=series('final' if final else 'available')
    keys=[k for k in fits if not k.startswith(('thin_','periodout_'))]
    if final:export(cases)
    csvfile('sensitivity.csv',wide(fits,keys))
    for name,size in [('periodout_',40),('thin_',48)]:
        group=sorted([k for k in fits if k.startswith(name)],key=lambda v:int(v.split('_')[-1]))
        if final:assert len(group)==size,group
        vals=wide(fits,group)
        if not vals:continue
        csvfile(name.rstrip('_')+'.csv',vals)
        print(name,len(group),sum(q['method']=='MCMC' for q in vals),flush=True)
        for k in ['m_b_median','i_b_median','m_C_median','mutual_median','p_retro']:
            data=[(q[k],q['test']) for q in vals]
            print(k,min(data),max(data),flush=True)
    ev=load(OUT/'reflex_evidence.json')
    if (OUT/'gates'/'transfer_bf.json').exists():ev.update(load(OUT/'gates'/'transfer_bf.json'))
    if (OUT/'gates/split_bf.json').exists():ev.update(load(OUT/'gates/split_bf.json'))
    reports=[]
    for k,j in EVKEY.items():
        if j not in ev or k not in fits:continue
        v=ev[j]
        if not v['good_overlap']:continue
        reports.append(dict(test=k,log_ratio=v['log_bf'],jackknife_se=v['jackknife_se'],ratio=v['bf'],
                   lowest_group=min(v['group_log_bf']),largest_group=max(v['group_log_bf']),
                   eff_full=v.get('weight_full',{}).get('ess',''),eff_control=v.get('weight_control',{}).get('ess','')))
    if final:assert {q['test'] for q in reports}==set(EVKEY)
    csvfile('reflex.csv',reports)
    typeset(fits,{q['test']:q for q in reports})
    print('exported',len(cases),len(fits),flush=True)
    return fits


def typeset(fits,ev):
    rows=[r'% Generated from fitted chains or validated weights by inference/robustness.py',
          r'\begin{table*}[t]',r'\centering',r'\small',r'\renewcommand{\arraystretch}{1.06}',
          r'\caption{Changes to the astrometry, velocity model and priors\label{tab:changes}}',
          r'\begin{tabular}{llrrrrrrr}',r'\toprule',
          r'Change & Method & $\mbb$ & $\ib$ & $\mC$ & $\iC$ & $\mutual$ & $P_{\rm ret}$ & $\ln B$ \\',
          r'& & $(\mj)$ & (deg) & $(\mj)$ & (deg) & (deg) & (\%) & \\',r'\midrule']
    groups=[
        [('extended','Reference'),('extended_gaia0',r'No b signal in \gaia'),('extended_gate4','Gate 4 only'),
         ('gate_noise','Free extra scatter in gates 7--9'),('field_noise','Field-based scatter in gates 7--9'),
         ('extended_field',r'Field scatter and $s_{\rm tr}=20.6\,\uas$'),
         ('formal_gaussian',r'No extra CCD noise'),('t6',r'Student $t_6$ CCD errors'),
         ('extended_fixed60',r'Fixed $s_{\rm tr}=60\,\uas$'),('period','Shared offset per visibility period'),
         ('periodout_22','Omit visibility period 23')],
        [('extended_nohip',r'Omit \hip'),('local',r'Local \hip\ calibration'),('rawhip',r'No \hip\ mean correction'),
         ('hip_orbit_2',r'Common $2$ mas per \hip\ orbit'),('extended_nosp','Omit SPHERE'),
         ('extended_old','Published SPHERE positions'),('no2016','Omit 2016 H2'),('imaging_wide','Double SPHERE uncertainties'),
         ('extended_nogravity','Omit GRAVITY'),('no_floor','Formal GRAVITY errors'),('extended_gravity_wide','Wider GRAVITY errors')],
        [('public','Public RVs'),('public_esa',r'Public RVs and ESA \hip'),('extended_nightly','Nightly RVs'),
         ('extended_gp','Correlated RVs'),('extended_rvt6',r'Student $t_6$ RV errors'),
         ('star_0.976_0.049',r'Prior $M=(0.976\pm0.049)\,\ms$'),('flat_i',r'Uniform $\ib$')]
    ]
    for j,group in enumerate(groups):
        if j:rows.append(r'\midrule')
        for k,label in group:
            if k not in fits:continue
            _,q=fits[k]
            method='W' if 'check' in q else 'M'
            values=[label,method]
            for z,n in [('m_b',3),('i_b',1),('m_C',2),('i_C',2),('mutual',1)]:
                values.append(f"{q[z][2]:.{n}f}")
            values.append(f"{q['retro']*100:.1f}")
            values.append(f"{ev[k]['log_ratio']:.2f}" if k in ev else r'\ldots')
            rows.append(' & '.join(values)+r' \\')
    rows.extend([r'\bottomrule',r'\end{tabular}',
       r'\tablecomments{Entries are posterior medians except for the probability $P_{\rm ret}=P(\mutual>90\degrs)$ and the natural log of the evidence ratio for the \gaia\ reflex of b under each error model. M denotes separate chains and W denotes importance weighting with overlap checks. The no-reflex control retains b in the other data. The visibility periods are numbered from 1. The wider GRAVITY errors add 0.25~mas per night and 0.30~mas common to the two visits. Intervals and numerical diagnostics are provided in the accompanying tables.}',r'\end{table*}'])
    write('changes.tex','\n'.join(rows))


if __name__=='__main__':
    c=argparse.ArgumentParser()
    c.add_argument('--preview',action='store_true')
    tabulate(not c.parse_args().preview)
