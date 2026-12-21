import sys
sys.argv=['mismatch.py','corr','125']
exec(open('injection.py').read().split('Y=np.linalg')[0])
for scale,amp in [(100,.04),(6,.065),(100,.06)]:
 Y=np.linalg.cholesky(block_diag(A+amp**2*kernel(t,scale),R))@rng.normal(size=(N,3000))
 null=search(Y)
 print(scale,amp,np.quantile(null[:,0],.99),sum(null[:,0]>=obs[0]),flush=True)
