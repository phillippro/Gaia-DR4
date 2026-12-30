"""Independent conditional fits in the candidate cell for the two
mass scales and alternative ways of handling probable contamination.
Use the corresponding lower-dimensional fits with identical reductions.
"""
import direct_regions as dr
import contrast as ct
from contrast import sr,HERE,sys,os,write
dr.Fit=ct.Fit
class Special(dr.Target,ct.Fit):pass
dr.Target=Special
dr.independent=ct.reference
dr.root_old=sr.ROOT
sr.ROOT=sr.ROOT.parent/'cdirect'
sr.S=dr.S=HERE/'cdirect'
def main():
    act=sys.argv[1];cases=sys.argv[2].split(',')
    if act=='check':
        z=[dr.verify(c,'fourfive',j,n=12) for c in cases for j in (2,3)]
        write(HERE/sys.argv[3],z)
        print('checks',len(z),max(r['error'] for r in z))
        return
    assert act in ('direct','path')
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    r,i=divmod(ix//2,len(cases))
    dr.run(cases[i],'fourfive',ix%2+2,r,int(sys.argv[3]),int(sys.argv[4]),act=='path')
if __name__=='__main__':main()
