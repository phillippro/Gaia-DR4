from fit import *
M=Model(0,22);d=np.load('b0_22_22.npz');j=d['L'].argmax();m,o=M.pars(d['X'][j]);out=np.zeros(3)
flag=fn(22,m,o,M.ts,0,out,o[:,0].min()/64,100000.)
with open('stability.csv','a') as f:print(0,22,22,j,64,flag,*out,sep=',',file=f)
