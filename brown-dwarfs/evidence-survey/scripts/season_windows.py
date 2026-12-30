"""Narrow-window bridge for independent HD 13724 stellar-noise models.

Load the activity-aware library before any base model imports. Reuse all
already completed fits of exactly the same physical prior and target.
"""
import season_rvq as sq
import stellar_bridge as br
import stellar_bands as sb
import season137 as sc
import os,sys
def init(b,r):
    key,setting,k,l,u=sb.source(b)
    assert key=='hd13724' and k=='13724'
    d=sc.make(setting+'+all',r)
    d['win']=b
    return d
def make(b,r):return sc.build(init(b,r))
old=sb.inputA
def get(b,r,j):
    if b[2:]=='32':return old(b,r,j)
    name={'347':'d','142':'c'}[b[2:]]+('b' if j==3 else '')
    key,s,k,l,u=sb.source(b)
    assert sc.period[name[0]]==(l,u)
    return sc.source(s+'+all',name,r)
if __name__=='__main__':
    sb.init=init;sb.model=make;sb.inputA=get
    sb.sample.Model=sc.Stellar
    br.loadmodel=sq.model;br.reference=sq.ref
    _,cmd,bset,*args=sys.argv
    names=bset.split(',')
    d,v=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(names))
    b=names[v]
    if cmd=='check':sb.trial(b)
    elif cmd=='fit':
        r,side=divmod(d,2)
        assert b[2:]=='32' and r in (0,1)
        sb.fit(b,r,side,int(args[0]))
    else:
        assert cmd=='run'
        br.main(b,d,args[0],int(args[1]),int(args[2]),int(args[3]),[0,1])
