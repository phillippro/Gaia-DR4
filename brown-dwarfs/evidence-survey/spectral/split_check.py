"""Repeat split-band simultaneous fits in the original pixels, both signs."""
import gradient_check as gc
import split_limits as sl
from strip_more import N,eligible,run,bg,snapshot
import sys
def select(key):
    out=[]
    for r in bg.read(sl.ROOT/key/'split.csv'):
        if r['spec']!='max' or r['subset']!='full' or float(r['gradient'])!=.25:continue
        if r['model']not in ('zero','published') or float(r['cap'])not in (.5,.7):continue
        out.append(dict(name='both'+str(round(100*float(r['cap'])))+r['model'],**r))
    assert len(out)==len({r['name']for r in out})==4
    return out
if __name__=='__main__':
    i=int(sys.argv[1]);action=sys.argv[2];codes=sys.argv[3].split(',')
    gc.read=select
    if action=='apply':
        key=codes[i//N];h=eligible()[i%N]
        parts=gc.experiment(key,h)
        run(h,[q[0]for q in parts],experiments=parts,folder=sl.ROOT/key)
    if action=='reduce':
        key=codes[i];root=sl.ROOT/key
        bg.save(root/'selected.csv',select(key))
        snapshot(gc.experiment(key,0),root,root,True)

