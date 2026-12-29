"""Check fit tables without a scientific Python install or a cluster."""
from pathlib import Path
import sys
import math
from collections import Counter,defaultdict
from hashlib import sha256
from catalog import HERE,OUT,BANDS,read,runs,held,errors,observed_ratio,comparisons

def require(ok,why):
    if not ok:raise ValueError(why)

def manifest(path):
    lines=path.read_text().splitlines()
    for line in lines:
        h,f=line.split('  ',1)
        p=path.parent/f
        require(p.is_file() and sha256(p.read_bytes()).hexdigest()==h,str(p))
    return len(lines)

def inputs():
    data=read(HERE/'measurements.csv')
    require(Counter(x['channel'] for x in data)==dict(zip(BANDS,[46,38,38,31,39,19,19])),'data counts')
    require(sum(held(x) for x in data)==52,'test interval')
    lines=(HERE/'inputs.dat').read_text().splitlines()
    n,nf=map(int,lines[0].split()[:2])
    require(n==230 and nf==121 and len(lines)==1+n+14+76,'dimensions')
    times=[]
    for x,line in zip(data,lines[1:]):
        t,b,y,e=map(float,line.split())
        require((t,b,y,e)==tuple(float(x[k]) for k in ('day','band','flux','error')),'measurement')
        require(BANDS[int(b)]==x['channel'] and e>0 and y>0 and t>0,'coordinate')
        times.append(t)
    require(times==sorted(times),'time order')
    require([x['day'] for x in data if x['channel']=='W1']==[x['day'] for x in data if x['channel']=='W2'],'IR visits')
    for row in lines[1+n:1+n+14]:
        require(len(row.split())==nf and all(map(math.isfinite,map(float,row.split()))),'response')
    w=[list(map(float,row.split())) for row in lines[-76:]]
    for j,row in enumerate(w):
        i=j%19
        require(len(row)==19 and row[i]>0 and all(x==0 for x in row[i+1:]),'IR whitening')
    return data,w

def replay(data,w,record,pred):
    # Independent Python evaluation from rounded predicted fluxes.
    f=1.7 if record['case']=='wide_errors' else 1.
    ir=[[],[]]
    scores=[0.]*7
    for row in pred:
        o=data[int(row['i'])]
        b=int(o['band'])
        y,e=float(o['flux']),float(o['error'])
        r=float(row['best'])-y
        if b<5:
            s=math.hypot(e,f*(.25 if b==4 else .14)*y)
            scores[b]+=math.log(.375/s)-2.5*math.log1p((r/s)**2/4)
        else:
            ir[b-5].append(r)
    for b,res in enumerate(ir):
        for j,v in enumerate(res):
            u=w[19*(b+2*int(f>1))+j]
            z=sum(a*b0 for a,b0 in zip(u,res))
            scores[5+b]+=math.log(u[j]/math.sqrt(2*math.pi))-.5*z*z
    return max([abs(s-float(record[b])) for s,b in zip(scores,BANDS)]+[abs(sum(scores)-float(record['maxLogL']))])

def grouped(filename,keys):
    obj=defaultdict(list)
    for row in read(OUT/filename):
        obj[row['run']].append(row)
    require(set(obj)==keys,filename)
    return obj

def ordered(r,qs):
    v=[float(r[q]) for q in qs]
    require(all(map(math.isfinite,v)) and v==sorted(v),r)

def verify():
    manifest(HERE/'runner.sha')
    data,w=inputs()
    expected=list(runs())
    keys={d['run'] for d in expected}
    fits=read(OUT/'runs.csv')
    require(len(fits)==len(keys)==len(set(x['seed'] for x in fits))==177,'fit count')
    require({x['run'] for x in fits}==keys,'missing fit')
    records={r['run']:r for r in fits}
    traces=grouped('trace.csv.gz',keys)
    pars=grouped('parameters.csv',keys)
    derived=grouped('derived.csv',keys)
    pred=grouped('predictions.csv.gz',keys)
    testkeys={r['run'] for r in expected if r['case']=='block'}
    test=grouped('heldout.csv',testkeys)
    forecasts=grouped('forecast.csv',testkeys)
    worst=0.
    for e in expected:
        key=e['run']
        r=records[key]
        n=e['n']
        require(all(r[k]==str(v) for k,v in e.items()),key)
        require(all(math.isfinite(float(v)) for k,v in r.items() if k not in ('case','run','family')),key)
        trace=traces[key]
        require(len(trace)==int(r['stages']) and int(r['evals'])==n*(1+e['steps']*len(trace)),key)
        require(abs(float(trace[-1]['logZ'])-float(r['logZ']))<1.e-6 and float(trace[-1]['beta'])==1.,key)
        require(abs(float(trace[-1]['maxLL'])-float(r['maxLogL']))<1.e-6,key)
        ordered(r,('grid16','grid50','grid84'))
        old=0.
        for j,a in enumerate(trace):
            beta=float(a['beta'])
            require(int(a['step'])==j+1 and old<beta<=1 and 0<float(a['acceptance'])<1,key)
            require(.77-1.e-7<=float(a['ESS'])/n<=1.+1.e-7,key)
            require(all(math.isfinite(float(v)) for k,v in a.items() if k!='run'),key)
            old=beta
        def index(rows):
            require(len({p['name'] for p in rows})==len(rows),key)
            for p in rows:
                ordered(p,('q05','q16','q50','q84','q95'))
                require(math.isfinite(float(p.get('best',0))),key)
            return {p['name']:p for p in rows}
        p=index(pars[key]);q=index(derived[key])
        family=e['family']
        case=e['case']
        dim=(14 if case=='optical' else 20)+[1,2,3,6,4][e['model']-1]+3*int(family=='M3e')
        require(len(p)==dim+14 and float(q['Erad_Emax']['q95'])<1.01,key)
        if family=='M4c':require(float(p['gap']['q95'])==0. and float(q['gap16']['q95'])==0.,key)
        if family=='M3e':require(1<=float(p['steepness']['q50'])<=30 and 'lateEff_eff' in q,key)
        if case=='cooler_late':require(max(float(p[k]['q95']) for k in ['T430','T1200'])<=12000,key)
        if case.startswith('D'):require(all(float(p['D'][z])==float(case[1:]) for z in ('q05','q95')),key)
        indices=[i for i,d in enumerate(data) if not (case=='block' and held(d)) and not (case=='optical' and int(d['band'])>=5)]
        require([int(x['i']) for x in pred[key]]==indices,key)
        for row in pred[key]:
            ordered(row,('q16','q50','q84'))
            require(float(row['best'])>=0 and math.isfinite(float(row['best'])) and float(row['q16'])>=0,key)
        discrepancy=replay(data,w,r,pred[key])
        require(discrepancy<1.e-4,(key,'log-likelihood mismatch',discrepancy))
        worst=max(discrepancy,worst)
        if case=='block':
            require([int(x['i']) for x in test[key]]==[i for i,d in enumerate(data) if held(d)],key)
            for row in test[key]:ordered(row,('q05','q16','q50','q84','q95'))
            metric,=forecasts[key]
            for name,x in errors(data,test[key]).items():require(abs(float(metric[name])-x)<1.e-9,key)
            for b in ('G','Ha'):
                require(abs(float(metric[b+'_observed'])-observed_ratio(data,b))<1.e-9,key)
                ordered(metric,[b+'_q'+z for z in ('05','16','50','84','95')])
    summary=read(OUT/'comparison.csv')
    compare=comparisons(fits)
    require(len(summary)==len(compare)==52,'case count')
    for a,b in zip(summary,compare):
        for k,v in b.items():require(a[k]==v if isinstance(v,str) else abs(float(a[k])-v)<1.e-8,(a,b))
    checks=read(OUT/'sampler_check.csv')
    require(len(checks)==6 and max(abs(float(x['error'])) for x in checks)<1.4,'toy integrals')
    print('PASS 177 fits, 52 comparison rows, 21 block tests, 6 analytic sampler checks')
    print('Largest discrepancy in replayed log likelihood %.3g'%worst)
    print('Total likelihood evaluations in the SMC loops',sum(int(x['evals']) for x in fits))

def check_release():
    from diagnostics import summary
    for name,rows in summary().items():
        supplied=read(OUT/name)
        require(len(rows)==len(supplied),name)
        for expected,actual in zip(rows,supplied):
            for k,v in expected.items():
                require(actual[k]==v if isinstance(v,str) else abs(float(actual[k])-v)<1.e-8,(name,k))
    checks=read(OUT/'equivalence_check.csv')
    records=read(OUT/'runs.csv')
    keys={r['run'] for r in records if r['family']=='M3e'}
    require(len(checks)==24 and {r['run'] for r in checks}==keys,'wind solution coverage')
    for row in checks:
        require(0<float(row['profile_mass_msun'])<=float(row['steady_mass_msun'])*1.00001,row)
        require(float(row['max_rel_heat'])<1.e-5 and float(row['max_rel_speed'])<1.e-5,row)
    for r in read(OUT/'equivalent_wind.csv'):
        require(float(r['lambda_profile_over_steady'])>0 and
                abs(float(r['wind_1e43'])/float(r['profile_1e43'])-1)<1.e-5,r)
    tasks=read(OUT/'slurm.csv')
    require(len(tasks)==67 and all(r['state']=='COMPLETED' and r['exit_code']=='0:0'
            and int(r['cpus'])==1 for r in tasks),'job completion')
    taskids={r['job_id'] for r in tasks}
    require(all(r['job']+'_'+r['task'] in taskids for r in records),'Slurm task map')
    print('PASS published sensitivity and prediction summaries, 24 equivalent profiles and Slurm records')

if __name__=='__main__':
    if len(sys.argv)==1:
        print('Verified',manifest(HERE/'SHA256SUMS'),'files')
        src=HERE.parent/'iin_review_v2'
        if src.is_dir():
            for r in read(HERE/'provenance.csv'):
                require(sha256((src/r['input']).read_bytes()).hexdigest()==r['sha256'],r['input'])
            print('Letter inputs match provenance.csv')
    elif sys.argv[1:]!=['--tables']:
        raise SystemExit('Usage: python3 verify.py [--tables]')
    verify()
    if len(sys.argv)==1:check_release()
