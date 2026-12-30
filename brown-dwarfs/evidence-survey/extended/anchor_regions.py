"""Use the Hipparcos and optical velocity fits as the parent distributions
for the wide-pair mass integrals and the independent restricted runs."""
import mass_profile as mp
import direct_regions as dr
from anchors import *
out=HERE/'aprofiles'
target=HERE/'arestricted'
arch=sr.ROOT
sr.ROOT=arch.parent/'adirect';sr.S=dr.S=target
dr.root_old=arch
dr.Fit=mp.Fit=Anchored
dr.independent=mp.independent=reference
class Special(dr.Target,Anchored):pass
dr.Target=Special
mp.out=out
mp.choose=lambda case:True
ll.lib=lambda:fn('aprofile.so')
def main():
    act=sys.argv[1];cases=sys.argv[2].split(',')
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    if act=='check':
        z=[]
        for c in cases:
            z+=mp.proof(c,10)
            if c.startswith('hd107692'):
                for j in (2,3):z.append(dr.verify(c,'fourfive',j))
        write(HERE/sys.argv[3],z)
        print('checks',len(z),max(r.get('error',r.get('err_dense')) for r in z))
        return
    r,i=divmod(idx//2,len(cases));case=cases[i]
    rep=r+int(sys.argv[5])
    if act=='mass':
        sr.ROOT=arch
        mp.run(case,rep,idx%2,int(sys.argv[3]),sys.argv[4])
    elif act in ('direct','path'):
        c,g=case.split(':')
        dr.run(c,g,idx%2+2,rep,int(sys.argv[3]),int(sys.argv[4]),act=='path')
    else:raise ValueError(act)
if __name__=='__main__':main()
