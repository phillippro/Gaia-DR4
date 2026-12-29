"""Export the reproducible tables. Use a compute allocation with the raw draws."""
import csv
from collections import defaultdict
import math
from pathlib import Path
import shutil
from catalog import HERE, OUT, read, write, runs, held, errors, comparisons, observed_ratio

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def derive(row):
    """Use matched draws, preserving correlations in ratios and wind dynamics."""
    v=row['v0']
    out={'L610_L245':row['L610']/row['L245'],
         'Erad_Emax':row['Erad3600_51']/row['Emax51']}
    if 'Mcsm' not in row:return out
    ratio=row['Mcsm']/row['Mej']
    d1=row['duration1']
    if 'gap' in row:
        a=row['massFrac1']
        u=ratio*a
        w=ratio*(1-a)/(1+u)
        out.update(start2=d1+row['gap'],gap16=row['R2_16']-row['R1_16'],
                   loading2_loading1=((1-a)/a)*(1+u)*(1+w/2)/(1+u/2)*d1/row['duration2'])
        v/=math.sqrt(1+u*(2+u)*min(1.,518/d1))
        if 518>out['start2']:
            v/=math.sqrt(1+w*(2+w)*min(1.,(518-out['start2'])/row['duration2']))
    else:
        v/=math.sqrt(1+ratio*(2+ratio)*min(1.,518/d1))
        if 'lateEff' in row:
            def eff(t):
                return row['lateEff']+(row['eff']-row['lateEff'])/(1+(t/row['transitionDay'])**row['steepness'])
            out.update(lateEff_eff=row['lateEff']/row['eff'],eff610_eff245=eff(610)/eff(245),
                       width10_90=row['transitionDay']*(9**(1/row['steepness'])-9**(-1/row['steepness'])))
    out['bulk518']=v
    return out

def summarize(base,record):
    samples=defaultdict(list)
    ll=[]
    with base.with_suffix('.draws').open() as f:
        for row in csv.DictReader(f):
            x={k:float(v) for k,v in row.items()}
            require(all(map(math.isfinite,x.values())),base)
            ll.append(x['logL'])
            for k,v in derive(x).items():samples[k].append(v)
    require(len(ll)==record['n'] and abs(max(ll)-float(record['maxLogL']))<1.e-6,base)
    require(max(samples['Erad_Emax'])<=1.01,('energy budget',base,max(samples['Erad_Emax'])))
    for k,v in samples.items():
        v.sort()
        def quant(p):
            return '%.10g'%v[int(.5+p*(len(v)-1))]
        yield dict(run=record['run'],name=k,q05=quant(.05),q16=quant(.16),q50=quant(.50),
                   q84=quant(.84),q95=quant(.95))

def collect():
    data=read(HERE/'measurements.csv')
    tables=defaultdict(list)
    for record in runs():
        key=record['run']
        base=HERE/'results'/key
        def table(ext):
            return read(base.with_suffix('.'+ext))
        job,task,seed,n,steps=map(int,base.with_suffix('.done').read_text().split())
        require([task,seed,n,steps]==[record[k] for k in ('task','seed','n','steps')],key)
        summary,=table('summary')
        for k in ('mode','model','n','steps'):
            require(int(summary.pop(k))==record[k],(key,k))
        fit=dict(record,job=job,**summary)
        tables['runs.csv'].append(fit)
        for r in table('pars'):tables['parameters.csv'].append(dict(run=key,**r))
        for r in table('trace'):tables['trace.csv.gz'].append(dict(run=key,**r))
        training=[i for i,d in enumerate(data) if record['case']!='block' or not held(d)]
        # Optical-only runs retain global indices in the raw files. Block
        # deletions have a compact training index which must be mapped back.
        for r in table('pred'):
            r['i']=training[int(r['i'])]
            tables['predictions.csv.gz'].append(dict(run=key,**r))
        if record['case']=='block':
            pred=table('held')
            for r in pred:tables['heldout.csv'].append(dict(run=key,**r))
            metric=dict(run=key,family=record['family'],**errors(data,pred))
            for r in table('ratio'):
                b=r['channel']
                metric[b+'_observed']=observed_ratio(data,b)
                for k in ('q05','q16','q50','q84','q95'):
                    metric[b+'_'+k]=r[k]
            tables['forecast.csv'].append(metric)
        tables['derived.csv'].extend(summarize(base,fit))
        print('Read',key,flush=True)
    tables['comparison.csv']=comparisons(tables['runs.csv'])
    OUT.mkdir(exist_ok=True)
    for filename,rows in tables.items():
        print(filename,len(rows),flush=True)
        write(OUT/filename,rows)
    shutil.copyfile(HERE/'sampler_check.csv',OUT/'sampler_check.csv')
if __name__=='__main__':
    collect()
