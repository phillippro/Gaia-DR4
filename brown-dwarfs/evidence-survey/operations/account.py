"""Verify Slurm records against the submitted arrays and linked reruns.
Run with --final to require all listed work to be settled. Counts are array
elements. CPUTimeRAW counts allocated core seconds rather than actual usage.
Slurm Start/End are calendar times in China Standard Time UTC+8.
"""
import sys,csv,collections,datetime
from pathlib import Path
D=Path(__file__).resolve().parent
def read(n,delimiter=','):
    with (D/n).open() as f:return list(csv.DictReader(f,delimiter=delimiter))
def write(n,records):
    with (D/n).open('w') as f:
        w=csv.DictWriter(f,list(records[0]));w.writeheader();w.writerows(records)
def sec(s):
    n,*v=s.split('-');days=0
    if v:days=int(n);n=v[0]
    return 86400.*days+sum(60.**k*float(x) for k,x in enumerate(n.split(':')[::-1]))
def audit(strict=False):
    seen=read('ledger.csv')
    assert len(set(r['job'] for r in seen))==len(seen)
    ids={r['job'] for r in seen}
    data=read('accounting.psv','|')
    if not strict:
        # During dispatch sacct --array may show both the former pending
        # range and a newly allocated job. Reject any other duplicate.
        jobs=collections.defaultdict(list)
        for r in data:jobs[r['JobID']].append(r)
        for j,x in jobs.items():
            if len(x)>1:
                assert len(x)==2 and sorted(r['State'] for r in x) in [
                    ['PENDING','RUNNING'],['CONFIGURING','PENDING'],['COMPLETED','PENDING']],(j,x)
                x[:]=[r for r in x if r['State']!='PENDING']
        data=[x[0] for x in jobs.values()]
    assert len(set(r['JobID'] for r in data))==len(data)
    comps=collections.defaultdict(list)
    for r in data:
        r['State']=r['State'].split()[0]
        pid=r['JobID'].partition('_')[0]
        assert pid in ids,pid
        comps[pid].append(r)
        if r['State']=='COMPLETED':assert r['ExitCode']=='0:0'
    assert set(comps)==ids,sorted(ids-set(comps))
    repl={}
    for x in read('retries.csv'):
        for j in x['indices'].split():
            item=x['job']+('_'+j if j!='*' else '')
            assert item not in repl
            repl[item]=x['replacement']
    done=set();others=set();summaries=[]
    for pid,obs in comps.items():
        good=[r for r in obs if r['State']=='COMPLETED']
        pending=[r for r in obs if r['State'] in ['PENDING','RUNNING','CONFIGURING','COMPLETING']]
        rest=[r for r in obs if r not in good and r not in pending]
        done.update(r['JobID'] for r in good)
        others.update(r['JobID'] for r in rest)
        summaries.append(dict(job=pid,name=obs[0]['JobName'],partition=obs[0]['Partition'],
            total=len(obs),complete=len(good),pending=len(pending),other=len(rest),
            allocated_core_s=sum(int(r['CPUTimeRAW']) for r in good),
            user_system_s=round(sum(sec(r['TotalCPU']) for r in good),3),
            unresolved_core_s=sum(int(r['CPUTimeRAW']) for r in rest)))
    # A replacement can itself fail in a validation step. Require successful
    # leaves for its entire array, including subsequent precision reruns.
    assert set(repl.values())<=ids
    def leaves(x,path=()):
        assert x not in path,(x,path)
        if x in done:return 0,1,True
        if x not in repl:return 0,0,False
        children=[leaves(o['JobID'],path+(x,)) for o in comps[repl[x]]]
        return 1+max(a for a,b,c in children),sum(b for a,b,c in children),all(c for a,b,c in children)
    proof=[]
    for x in sorted(others):
        depth,success,settled=leaves(x)
        proof.append(dict(element=x,replacement=repl.get(x,''),depth=depth,
                          complete_leaves=success,settled=int(settled)))
    if proof:write('retry_checks.csv',proof)
    missing={v['element'] for v in proof if not v['settled']}
    if missing:print('needs audit',sorted(missing))
    if strict:
        assert others==set(repl),sorted(others^set(repl))
        assert all(not r['pending'] for r in summaries)
        assert not missing,sorted(missing)
    write('costs.csv',sorted(summaries,key=lambda v:v['job']))
    cnt=collections.Counter(r['State'] for r in data)
    state=dict(arrays_or_single_jobs=len(ids),array_elements=len(data),successful=len(done),
       active=sum(q['pending'] for q in summaries),failed=cnt['FAILED'],cancelled=cnt['CANCELLED'],
       out_of_memory=cnt['OUT_OF_MEMORY'],audited=len(others-missing),unresolved=len(missing),chained=sum(q['depth']>1 for q in proof),
       successful_core_hours=round(sum(q['allocated_core_s'] for q in summaries)/3600.,3),
       successful_cpu_hours=round(sum(q['user_system_s'] for q in summaries)/3600.,3),
       first_CST=min(k['Start'] for k in data if k['Start'].startswith('20')),
       last_CST=max(k['End'] for k in data if k['JobID'] in done))
    write('summary.csv',[state])
    print(state)
if __name__=='__main__':audit('--final' in sys.argv)
