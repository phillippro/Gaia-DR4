"""Allow the CD-35 B limb contrast to change smoothly with wavelength.

Linear interpolation in central wavelength. Brightness nonnegativity at
both endpoints enforces it throughout this part of the spectrum.
"""
import sys
from strip_more import *
from strip_patterns import MODES
ROOT=sm.OUT/'gradient'
def color(h):
    r=next(t for t in bg.read(sm.D/'basis_manifest.csv')if int(t['h'])==h)
    x=(float(r['wl'])-1630.)/150.
    assert -1.<x<1.
    return x
def definitions(s,h):
    x=color(h)
    for name,a,b,k,target in tests(s):
        yield name,x*a,x*b,k,target
def one(i,codes):
    k,h=divmod(i,N);key=codes[k]
    h=eligible()[h];path=ROOT/key
    g=list(definitions(key,h))
    run(h,[x[0]for x in g],experiments=g,folder=path)
if __name__=='__main__':
    j=int(sys.argv[1]);m=sys.argv[2];sources=sys.argv[3].split(',')
    if m=='epochs':one(j,sources)
    if m=='reduce':
        k=sources[j];path=ROOT/k
        snapshot(list(tests(k)),path,path,True)
