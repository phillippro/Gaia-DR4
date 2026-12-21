import numpy as np,pandas as pd
from itertools import permutations
from pathlib import Path
# Expose the projected data, projector and possible relative shifts from test.py.
s=Path('test.py').read_text().split("if __name__=='__main__'")[0]
s=s.replace('def make(arm,drop=False,maskha=False):','def make(arm,inject=None,skip=None):\n drop=False;maskha=False')
s=s.replace("if drop and p.stem=='774504023':continue","if p.stem==skip:continue")
# Mix in observed frame before continuum filtering and velocity alignment; preserve observed S/N.
s=s.replace('spect=continuum(wh,fg)','''spect=continuum(wh,fg)
   if inject is not None:
    # Obtain instrumental zero point of the unmodified exposure for injection only.
    def obj0(shift):
     g=np.interp(grid+shift,hr,spect);tmp=np.interp(grid,hr,templates[4900,0]);m=np.abs(wave-6564.6)>10
     return -np.corrcoef(g[m],tmp[m])[0,1]
    old=minimize_scalar(obj0,bounds=(v1-10.71-22,v1-10.71+22),method='bounded').x
    blue=(wg>=lo)&(wg<=hi);rr=area*np.mean(sec[blue])/np.mean(pri[blue]);ff=rr/(1+rr)
    ts=(templates[6200,inject]+templates[6300,inject])/2
    # Mix the companion into the extracted flux before fitting the primary velocity again.
    # Restore measured photon variance at native pixels with a seeded independent draw.
    t2=np.interp(xx-old+1.497*v1,hr,ts)
    base=np.interp(xx,hr,smooth(fg,600))
    rng=np.random.default_rng(int(p.stem)+(0 if arm=='B' else 100))
    noise=rng.normal(size=len(xx))*np.sqrt(1-(1-ff)**2)/np.sqrt(np.maximum(iv,1e-20))
    combined=(1-ff)*f+ff*base*(1+t2)+noise
    fg=np.interp(hr,xx[good],combined[good]);spect=continuum(wh,fg)
''')
s=s.replace('return wave,r,np.array(P),np.array(I),np.array(meta),lr','return r,proj,grid,hr,templates,np.array(vrel)')
ctx={'__name__':'phase_dependencies'};exec(s,ctx)
def scores(arm,inj):
 r,proj,g,hr,temp,v=ctx['make'](arm,inject=inj)
 ps=np.array(list(permutations(range(len(v)))))
 Z=[];N=[]
 for speed in ctx['spds']:
  T=np.array([np.interp(g-u,hr,temp[6200,speed]) for u in v]);dots=[];norms=[]
  for ix in ps:
   mod=proj(T[ix]);dots.append((mod*r).sum());norms.append((mod*mod).sum())
  Z.append(dots);N.append(norms)
 return np.array(Z),np.array(N)
results=[]
for inj in [None,*ctx['spds']]:
 z,n=scores('B',inj);zr,nr=scores('R',inj);score=(z+zr)/np.sqrt(n+nr)
 # Studentize each model width by its empirical phase-scramble scatter.
 sc=(score-np.median(score,axis=1)[:,None])/np.std(score,axis=1)[:,None];mx=sc.max(axis=0)
 results.append([str(inj),len(mx),np.mean(mx>=mx[0]-1e-10),ctx['spds'][np.argmax(sc[:,0])],mx[0],np.quantile(mx,.99)])
 print(results[-1],flush=True)
pd.DataFrame(results,columns=['injected_vsini','permutations','phase_rank_fraction','best_vsini','correct_score','scramble_99pct']).to_csv('phase.csv',index=False)
