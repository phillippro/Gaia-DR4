"""Matched, same-build lag check on the selected pair. See from_start.md."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd

import analyse
import endpoints
from slurm.collect import stream_table,summary,traces

HERE=analyse.HERE
WORK=HERE/'work/initial_lag'
CONFIGS={f'start{q}e{p}':(10.**q,10.**(-p)) for p in (8,10) for q in (7,8)}
PAIR=(124,125)
TARGET=2_000_000
FOLLOW=1000


def compile_programs(dest,root=HERE):
    """Build the same driver twice. A different checkpoint magic prevents model mixing."""
    flags=['-std=c99','-O3','-fno-math-errno','-ffp-contract=off','-D_GNU_SOURCE',
           '-DLIBREBOUND','-DLIBREBOUNDX','-Wno-unknown-pragmas','-I.',
           '-Iwork/vendor/rebound-4.6.0/src','-Iwork/vendor/reboundx-4.6.2/src','-Wall','-Wextra']
    cc=os.environ.get('CC','cc')
    info=dict(compiler=subprocess.check_output([cc,'--version'],text=True).splitlines()[0],
              flags=flags,hashes={})
    for q in [7,8]:
        folder=dest/f'q{q}'
        folder.mkdir(parents=True)
        for name in ('direct.c','model.h','endpoints.c'):
            s=(root/name).read_text()
            if q==8 and name=='model.h':
                assert s.count('i?Qp:1e7')==1
                s=s.replace('i?Qp:1e7','i?Qp:1e8')
            if q==8 and name=='direct.c':
                assert s.count('0x4850374941531501ULL')==1
                s=s.replace('0x4850374941531501ULL','0x4850374941531508ULL')
            (folder/name).write_text(s)
        for exe in ['direct','endpoints']:
            subprocess.run([cc,*flags,str(folder/(exe+'.c')),'work/obj/lib.a','-lm',
                            '-o',str(folder/exe)],check=True,cwd=root)
        for path in sorted(folder.iterdir()):
            info['hashes'][str(path.relative_to(dest))]=sha256(path.read_bytes()).hexdigest()
    (dest/'build.json').write_text(json.dumps(info,indent=2)+'\n')


def start(name,j,dest=WORK,root=HERE,age=TARGET):
    q,eps=CONFIGS[name]
    folder=dest/'runs'/name
    folder.mkdir(parents=True,exist_ok=True)
    exe=dest/('q7' if q==1e7 else 'q8')/'direct'
    meta=json.loads((dest/'build.json').read_text())
    assert sha256(exe.read_bytes()).hexdigest()==meta['hashes'][str(exe.relative_to(dest))]
    args=[exe,str(j),folder,str(age),'0',str(FOLLOW),str(eps),'10000','1']
    with (dest/f'{name}_{j}.log').open('a') as log:
        subprocess.run(args,check=True,cwd=root,stdout=log,stderr=subprocess.STDOUT)
    x=analyse.read_table(folder/str(j)/'latest.tsv').iloc[0]
    assert x.reason in {'age','post_capture','terminal'} and x.state!='failed'
    assert x.j==j and x.eps==eps and x.Qp==10000. and x.gr==1 and x.ias_warnings==0
    assert math.isclose(x.tau_A*q,x.tau_b*1.e4,rel_tol=1.e-13)
    print(name,j,x.reason,x.state,x.yr,x.t_HJ,x.psi_first,flush=True)


def verify_build(root=HERE):
    with tempfile.TemporaryDirectory(dir=root/'work') as tmp:
        d=Path(tmp)
        compile_programs(d,root)
        for name in ('start7e8','start8e8'):
            for j in PAIR:
                start(name,j,d,root,age=1000)
        rows=[analyse.read_table(d/'runs'/name/'125/latest.tsv').iloc[0]
              for name in ('start7e8','start8e8')]
        assert math.isclose(rows[0].tau_A,10*rows[1].tau_A,rel_tol=1.e-13,abs_tol=0)
        assert rows[0].tau_b==rows[1].tau_b


def export(out,dest=WORK):
    out.mkdir(exist_ok=True,parents=True)
    all_rows=[];markers=[];bodies=[]
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        for name,(q,eps) in CONFIGS.items():
            folder=dest/'runs'/name
            data=summary(folder)
            done=[r for r in data if r['snapshot']=='latest']
            assert sorted(int(r['j']) for r in done)==list(PAIR)
            assert all(r['reason'] in ('age','post_capture','terminal') for r in done)
            all_rows+=data
            markers.extend(r for r in traces(folder) if int(r['mask'])>0)
            fn=Path(tmp)/(name+'.tsv.gz')
            endpoints.local_export(dest,dest/('q7' if q==1.e7 else 'q8')/'endpoints',[name],fn)
            import csv,gzip
            with gzip.open(fn,'rt') as f:
                bodies.extend(csv.DictReader(f,delimiter='\t'))
    for key,records in [('records',all_rows),('events',markers),('bodies',bodies)]:
        with (out/('start_'+key+'.tsv.gz')).open('xb') as f:
            stream_table(f, list(records[0]),records)
    with (out/'start_build.json').open('xb') as f:
        f.write((dest/'build.json').read_bytes())


def run(folder=analyse.RESULTS):
    """Reconstruct each endpoint. Report the two cluster comparisons separately."""
    data=analyse.read_table(folder/'start_records.tsv.gz')
    events=analyse.read_table(folder/'start_events.tsv.gz')
    bodies=analyse.read_table(folder/'start_bodies.tsv.gz')
    assert set(data.group)==set(bodies.group)==set(CONFIGS)
    assert not data.duplicated(['group','j','snapshot']).any()
    assert not bodies.duplicated(['group','j','body']).any()
    assert set(bodies.groupby(['group','j']).groups)=={(g,j) for g in CONFIGS for j in PAIR}
    lines=(HERE/'inputs/states.txt').read_text().splitlines()
    assert len(data[data.snapshot=='latest'])==8
    rows=[]
    def entry(v,q,site,group):
        assert v.gr==1 and v.Qp==1.e4 and v.id==65 and v.phase==2
        assert v.state in analyse.LOSS|{'active'} and v.ias_warnings==0
        assert v.reason in ('post_capture','age','terminal')
        assert 0<v.yr<=TARGET and v.t_HJ<=v.yr
        if v.reason=='age': assert v.yr==TARGET
        assert math.isclose(v.tau_A*q,v.tau_b*1.e4,rel_tol=1.e-13)
        initial=np.fromstring(lines[v.j],sep=' ')
        motion=initial[7]
        # direct.c writes both lags with %.12g. Require each saved digit.
        assert v.tau_A==float(format(1./(2.*motion*q),'.12g'))
        assert v.tau_b==float(format(1./(2.*motion*v.Qp),'.12g'))
        first=int(v.t_HJ>=0)
        retro=int(first and v.psi_first>90.)
        if first: assert 0<v.a_first<.1 and 0<=v.e_first<.1 and 0<=v.psi_first<=180
        elif v.state=='active': assert v.yr==TARGET
        if v.reason=='post_capture':
            assert first and abs(v.yr-v.t_HJ-(FOLLOW if site=='local' else 10000.))<.001
        return dict(build=site,group=group,j=v.j,B=v.B,eps=v.eps,QA=q,tau_A_s=v.tau_A*31557600.,
                    t_c10=v.t_c10,t_e90=v.t_e90,t_HJ=v.t_HJ,entry=first,retro_entry=retro,
                    period_first_d=math.tau*365.25/motion*(v.a_first/3.)**1.5 if first else np.nan,
                    psi_first=v.psi_first if first else np.nan,
                    observed_yr=v.yr,state=v.state,reason=v.reason,steps=v.steps,
                    ias_warnings=v.ias_warnings,cpu_s=v.cpu_s)
    for name,(q,eps) in CONFIGS.items():
        for j in PAIR:
            s=data[(data.group==name)&(data.j==j)]
            v=s[s.snapshot=='latest'].iloc[0]
            assert v.eps==eps and v.B==j%2
            assert s.yr.max()==v.yr
            assert (s.snapshot=='first').sum()==int(v.t_HJ>=0)
            assert (s.snapshot=='terminal').sum()==int(v.state!='active')
            ev=events[(events.group==name)&(events.j==j)]
            for bit,when in [(1,v.t_c10),(8,v.t_e90),(1024,v.t_HJ)]:
                t=ev.yr[(ev['mask']&bit)!=0].tolist()
                assert len(t)==int(when>=0) and (not t or abs(t[0]-when)<1.e-6)
            parts=bodies[(bodies.group==name)&(bodies.j==j)].sort_values('body')
            initial=np.fromstring(lines[j],sep=' ')
            b=initial[9:].reshape(-1,8)
            endpoints.reconstruct(v,parts,(b[:,0],b[:,1],initial[7]))
            rows.append(entry(v,q,'local',name))
    for name in ['full','retro10']:
        cluster=analyse.read_table(folder/(name+'_snapshots.tsv.gz'))
        for j in PAIR:
            v=cluster[(cluster.j==j)&(cluster.snapshot=='latest')].iloc[0]
            rows.append(entry(v,1.e7,'pi',name))
    result=pd.DataFrame(rows).sort_values(['j','eps','QA','build'],ascending=[True,False,True,True])
    analyse.save(result,folder/'start_comparison.tsv')
    return result


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    a=p.add_mutually_exclusive_group()
    a.add_argument('--build',action='store_true')
    a.add_argument('--integrate',type=int,choices=[1,2],metavar='WORKERS')
    a.add_argument('--export',type=Path)
    a.add_argument('--folder',type=Path,default=analyse.RESULTS)
    opt=p.parse_args()
    if opt.build:
        compile_programs(WORK)
    elif opt.integrate:
        with ThreadPoolExecutor(opt.integrate) as pool:
            jobs=[pool.submit(start,g,j) for g in CONFIGS for j in (125,124)]
            for job in jobs: job.result()
    elif opt.export:
        export(opt.export)
    else:
        print(run(opt.folder).to_string(index=False))
