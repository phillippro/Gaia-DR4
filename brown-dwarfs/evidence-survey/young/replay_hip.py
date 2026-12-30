"""Repeat all five hypotheses for the HIP 64892 IAD controls.
Share the base pilot, seeds and sample sizes across all four reductions.
"""
import os
import scan,measure
def main(n,b,r,start=0):
    k,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID')),5)
    assert 0<=k<8
    label='JKNU'[k//2]
    case=['base','strict'][k%2]
    scan.keys[3]='hip64892'+('' if label=='U' else label)
    scan.O=measure.O/('hip'+label)
    scan.write=lambda prefix,rows:measure.write('hip'+label+'_'+prefix,rows)
    for rep in range(int(start),int(start)+int(r)):
        scan.sortqmc(3+j*5+rep*25,case,'Hipupdate',int(n),int(b))
if __name__=='__main__':main(*scan.sys.argv[1:])
