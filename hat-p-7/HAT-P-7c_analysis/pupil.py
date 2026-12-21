from fft import *
from scipy.spatial.distance import cdist
from itertools import combinations
def cl(c,part=[]):
 if len(part)==9:
  yield part;return
 for r,i in enumerate(c):
  if len(c)-r+len(part)<9:break
  yield from cl([j for j in c[r+1:] if good[i,j]],part+[i])
err=cdist((yx[:,None]-yx).reshape(-1,2),yx)
ind=err.argmin(1).reshape(len(yx),-1)
for tol in [2,3,4]:
 good=err.min(1).reshape(len(yx),-1)<tol
 sols=[s for s in cl(list(range(36)),[36]) if len(set(ind[np.ix_(s,s)].ravel()))==73]
 if sols:break
print(tol,len(sols))
if sols:
 s=sols[0];p=yx[s];print(p)
 print([yx[ind[i,j]]-(yx[i]-yx[j]) for i,j in combinations(s,2)][:10])
