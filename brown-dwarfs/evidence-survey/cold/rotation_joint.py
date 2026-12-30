"""Repeat the J1316 paired astrometry after transporting A brightness.

The matched comparison equates reference light-centre displacements.
The actual change of component flux at each visit is retained in the
detector likelihood. Do not replace the visit-dependent light ratio
when propagating an image. The independent model needs no such match.
"""
from variable_arc import empirical
from depth_arc import Proposal,compute,WIN
from paired_arc import Pair,run_pair
from paired_signal import run
from select_list import save
from itertools import product
import sys,os
def generate(tag,arc,rep,level,count):
    step=.15+.7*((rep*.618034+.5)%1.)
    option=Proposal(arc,count,step,1.16 if rep%2 else 1.36)
    path=WIN/tag;path.mkdir(exist_ok=True)
    code=arc.code
    meta=[dict(tag=tag,code=code,form='common',rep=rep,offset=step,err=arc.c.err,**r)for r in option.meta]
    save(path/f'proposal_{code}_common_{rep}.csv',meta)
    compute(tag,code,'common',level,rep,'full',arc,option)
if __name__=='__main__':
    cmd,tag,shape,weight=sys.argv[1:5]
    arc,info=empirical('a1',shape,float(weight))
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if cmd=='state':generate(tag,arc,i,int(sys.argv[5]),int(sys.argv[6]))
    elif cmd=='system':
        pair=Pair(i,primary=arc,src=sys.argv[5])
        run_pair(tag,i,pair)
    elif cmd=='signals':
        src,targets,primaries,power,repeat,laws,rho,scale=sys.argv[5:13]
        pairs=list(product(map(int,targets.split(',')),map(int,primaries.split(','))))
        rep,j=divmod(i,len(pairs))
        pair=Pair(rep,N=1<<int(power),primary=arc,src=src)
        run(tag,*pairs[j],rep,int(power),int(repeat),laws.split(','),list(map(float,rho.split(','))),float(scale),pair)
    elif cmd=='mass':
        from paired_replay import replay
        src,signals,targets,primaries,power,repeat=sys.argv[5:11]
        pairs=list(product(map(int,targets.split(',')),map(int,primaries.split(','))))
        rep,j=divmod(i,len(pairs))
        pair=Pair(rep,N=1<<int(power),primary=arc,src=src)
        replay(tag,rep,*pairs[j],int(repeat),int(power),signals,pair)
    else:raise ValueError(cmd)
