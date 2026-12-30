"""Propagate registration choices for every B date, holding the c maps fixed."""
import os
from bracket_tile import measurement
dates='58681 58708 59453 60127 60428 60461 60462 60485 60491 60509 60515 60516 60834'.split()
# If every group contains just one file both definitions are identical.
jobs=[('careful',n) for n in dates]+[('files',n) for n in dates if n not in ('58681','58708','59453')]
if __name__=='__main__':
    case,n=jobs[int(os.environ['SLURM_ARRAY_TASK_ID'])]
    hd={'59453':'b206','60834':'b206','60127':'206'}.get(n,'h206')
    print(case,n,hd,flush=True)
    measurement(hd,n,mode='file' if case=='files' else 'pair',savecase=case)
