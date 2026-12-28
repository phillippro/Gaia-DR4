"""Recompute the additional magnitude, calibration and velocity checks offline."""
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
EXT=ROOT/'magnitude_extension'
STEPS = (
    'inputs', 'select_sample', 'split_first', 'field_targets', 'query_lists',
    'directions', 'parallaxes', 'detector_pairs', 'holdout', 'transfer',
    'colour', 'repeat', 'velocity_bound', 'epoch_study orbit',
    'epoch_study field', 'summaries', 'verify_extension',
)
def main():
    if sys.flags.optimize:raise SystemExit("Python assertions must be enabled")
    from reproduce import environment
    env=environment()
    for k,task in enumerate(STEPS,1):
        name,*args=task.split()
        print(f'[{k}/{len(STEPS)}] {task}',flush=True)
        subprocess.run([sys.executable,'-B','-u',str(EXT/(name+'.py')),*args],
                       cwd=EXT,env=env,check=True)
if __name__=='__main__':main()
