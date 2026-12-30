from fit import *
import fit
class Swapped(Model):
 def __init__(self,i,k):
  super().__init__(i,22)
  self.m0[[1,3]]=self.m0[[3,1]]
 def pars(self,x):
  m,o=super().pars(x)
  return m,o[[0,2,1]].copy()
fit.Model=Swapped
if __name__=='__main__':
 import spectral
 spectral.Model=Swapped
 i=int(sys.argv[1]);run(i,24,44,112,5);spectral.update(i,24,44)
