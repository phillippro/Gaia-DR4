"""Stand-alone J1351 RVS checks. Use the same templates as the larger survey."""
import rvs_pixel as r
from itertools import product
import os
CASE=[('gl752','all','main'),('gl752','all','safe'),('gl752','all','diag'),
      ('w21','all','main'),('w14','all','main'),('gj406','all','main'),
      ('gl752','core','main'),('gl752','metal','main'),
      ('gl752','split','main'),('w21','core','main'),('w21','metal','main'),
      ('w21','split','main')]
if __name__=='__main__':
    r.OUT=r.F/'w23'
    c=CASE[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    for visits in ('clean','all'):r.run('w23',*c,visits)
