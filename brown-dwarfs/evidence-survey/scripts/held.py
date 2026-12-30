"""Predict a GRAVITY observation from the rest. Same priors for every split.
The period windows are conditional diagnostics selected after seeing this dataset.
"""
from sample import run,config
from omissions import options
K='206893'
# The last three tests use original, published positions with all other data retained.
cases=[3,12,9,2,0]
def choices():
    # Reuse previous single-date null and free searches. Refit the other hypotheses from scratch.
    return [('P277',2,'fixed277'),('P500',2,'segment_470_540'),('A',1,'base'),
            ('AB500',3,'segment_470_540'),('AB',3,'base')]
def define(i,j):
    _,_,t=options()[cases[i]]
    assert len(t)==1
    if j>=5:return ('M0' if j==5 else 'B'),(0 if j==5 else 2),'base','omit%02d'%cases[i],t[0]
    name,m,p=choices()[j]
    return name,m,p,'test_%d_%s'%(i,name),t[0]
def go(i):
    rep=i//25;ix=i%25
    assert rep in (0,1)
    name,m,p,folder,t=define(ix%5,ix//5)
    run(K,m,2110440+i,660+60*rep,'rwalk' if rep==0 else 'rslice',1.-.1*rep,p,t,folder,.055,82)
if __name__=='__main__':
    import sys
    go(int(sys.argv[1]))

