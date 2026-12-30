"""Real-pixel validation of the wavelength-dependent surface fits.

Evaluate both orbital amplitudes using the same spectral extraction.
For the nominal model also refit each wavelength half and predict the
other half without learning its surface amplitude from that half.
"""
import gradient_limits as gl
import strip_gradient as sg
import numpy as np
import sys
from strip_more import N,eligible,run,bg,snapshot
ROOT=sg.ROOT/'confirm'
def read(key):
    rows=bg.read(sg.ROOT/key/'predictions.csv')
    if key=='emp':rows+=bg.read(sg.ROOT/key/'halves.csv')
    out=[]
    for x in rows:
        g=float(x['gradient']);k=float(x['cap']);mask=x['mask']
        if x['channels']!='all' or x['subset']!='full':continue
        if mask=='full':
            if k not in (.5,.7):continue
            if g!=.25 and not (key=='emp' and g in (.1,1.)):continue
        elif k!=.7 or g!=.25 or mask not in ('blue','red'):continue
        name=mask+str(round(100*g))+'x'+str(round(100*k))+x['model']
        out.append(dict(name=name,**x))
    assert len(out)==(16 if key=='emp'else 4)and len(set(r['name']for r in out))==len(out)
    return out
def experiment(key,h):
    x=sg.color(h);arms=[]
    for q in read(key):
        def c(k):return np.array([float(q[k+str(j)])for j in range(4)])
        a=c('g')+x*c('u');b=c('t')+x*c('v');v=float(q['velocity'])*.001
        assert max(abs(a)+abs(b))*float(q['pmax'])<=float(q['cap'])+1.e-7
        arms.append((q['name'],a,b,v,key))
    return arms
def solve(key):
    c=gl.load_gradient(key);out=[]
    for m in [1,2]:
        y=gl.setup(key,c,m,'full')
        a,v=gl.selected(y,'all',.25,'main')
        out+=a
    assert len(out)==36
    bg.save(sg.ROOT/key/'halves.csv',out)
if __name__=='__main__':
    j=int(sys.argv[1]);code=sys.argv[2];pool=sys.argv[3].split(',')
    if code=='learn':solve(pool[j])
    if code=='apply':
        blocks=[(k,r)for k in pool for r in range(4 if k=='emp'else 1)]
        k,r=blocks[j//N];h=eligible()[j%N]
        assays=experiment(k,h)[4*r:4*r+4]
        assert len(assays)==4
        run(h,[q[0]for q in assays],experiments=assays,folder=ROOT/k)
    if code=='reduce':
        k=pool[j];folder=ROOT/k;bg.save(folder/'selected.csv',read(k))
        snapshot(experiment(k,0),folder,folder,True)
