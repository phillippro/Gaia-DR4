"""Run point-mass controls in a local process pool, allowing completed jobs to be reused."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import subprocess
import hashlib
import argparse
import time

HERE = Path(__file__).resolve().parent
HEADER = ('j\tid\tphase\tB\teps\tqc0\tqmin\tqmax\tyr\tqstart\tt_c10\tt_c9\t'
          't_c8\tt_c65\tt_c3\tdE_E\tdL_L\tsteps\tcpu_s\n')


def run(folder,j,end,eps):
    output=folder/f'{j:03d}.tsv'
    if not output.exists():
        line=subprocess.check_output(['./work/control',str(j),str(end),str(eps)],
                                     cwd=HERE,text=True)
        assert len(line.split())==len(HEADER.split()) and int(line.split()[0])==j
        tmp=output.with_suffix('.part')
        tmp.write_text(line)
        tmp.replace(output)
    return output.read_text()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--end',type=int,default=10_000_000)
    p.add_argument('--eps',type=float,default=1.e-10)
    p.add_argument('--out',type=Path,default=HERE/'results'/'control.tsv')
    a=p.parse_args()
    signature=hashlib.sha256()
    for name in ['work/control','inputs/states.txt']:
        signature.update((HERE/name).read_bytes())
    signature.update(f'{a.end}:{a.eps}'.encode())
    work=HERE/'work'/'control_runs'/signature.hexdigest()[:16]
    work.mkdir(parents=True,exist_ok=True)
    print('Output in',work.relative_to(HERE),flush=True)
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        tasks={pool.submit(run,work,j,a.end,a.eps):j for j in range(192)}
        rows={}
        for i,k in enumerate(as_completed(tasks),1):
            rows[tasks[k]]=k.result()
            if i%8==0:
                print(f'{i}/192 in {time.monotonic()-start:.1f}s',flush=True)
    a.out.parent.mkdir(exist_ok=True,parents=True)
    a.out.write_text(HEADER+''.join(rows[k] for k in sorted(rows)))


if __name__=='__main__':
    main()
