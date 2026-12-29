from ratios import *
if __name__=='__main__':
 with Pool(3) as pool:pool.map(worker,[(32,j,4000) for j in range(3)])
