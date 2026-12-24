"""Independent chains when a deletion or broader error model has weak overlap.
Proposals are trained before changing the mask. The posterior density is always
evaluated on the new data. Use --own to train new proposals when the
reference fit provides a poor proposal.
"""
import argparse
import json
from sampling import start, finish, FITS


def run(trial,workers=4,keep=12000,own=False):
    proposal='extended'
    opt={}
    case='joint'
    if trial.startswith('thin_'):
        opt['seed']=int(trial.split('_')[1])
        case='joint_thin'
    elif trial.startswith('periodout_'):
        opt['drop_period']=int(trial.split('_')[1])
        if opt['drop_period']==22:
            proposal='extended_gate4'
    elif trial in ['gravity_wide','robust','fixed30']:
        case='joint_'+trial
        if trial=='robust':proposal=None
    else:raise ValueError(trial)
    name='extended_'+trial+('_own' if own else '')
    if own:proposal=None
    start(name,'extended',case,workers=workers,keep=keep,proposal=proposal,**opt)
    finish(name,workers)
    result=json.loads((FITS/name/'summary.json').read_text())
    diag=result['diagnostics']
    good=(max(s['rhat'] for s in diag.values())<1.01 and
          min(min(s['bulk'],s['tail']) for s in diag.values())>400.)
    print(trial, 'converged' if good else 'check diagnostics',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('trial',nargs='+')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--keep',type=int,default=12000)
    parser.add_argument('--own',action='store_true')
    args=parser.parse_args()
    for key in args.trial:run(key,args.workers,args.keep,args.own)
