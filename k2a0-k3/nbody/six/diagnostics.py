from model import *
import pandas as pd,glob
def split(x):
 a=x.reshape(2*len(x),-1)
 return np.sqrt((a.shape[1]-1)/a.shape[1]+a.mean(1).var(ddof=1)/a.var(axis=1,ddof=1).mean())
def summary(k):
 M=Model(k);N=M.N
 arr=[]
 for j in range(4 if N>=5 else 3):
  try:a=np.load('chain%d_%d.npy'%(k,j))
  except:continue
  if len(a)<(10000 if k==3 else 6000):continue
  arr.append(a[len(a)//2:])
 if not arr:return
 a=np.stack(arr)
 m=a[:,:,:N].copy();m[:,:,3:]=np.exp(m[:,:,3:])
 d={'A':m[:,:,0],'B':m[:,:,1],'C':m[:,:,2],'lp':a[:,:,-1]}
 if N>=4:d.update(D=m[:,:,3]*1047.35,Pd=a[:,:,M.O+12])
 if N>=5:
  i=M.O+18;mass=m[:,:,4];host=m[:,:,0 if k!=23 else 2]
  P=a[:,:,i];e=a[:,:,i+1];inc=a[:,:,i+3]
  reflex=(P/365.2569)**(2/3)*mass/(host+mass)**(2/3)
  d.update(E=mass*1047.35,Pe=P,ee=e,ie=inc*180/pi,K=2*pi*reflex*1731.4568368/P*np.sin(inc)/np.sqrt(1-e*e),alpha=reflex*28699)
 if N==6:d.update(F=1047.35*m[:,:,5],Pf=a[:,:,M.O+24])
 for t,q in d.items():
  print(k,t,len(arr),*np.round(np.quantile(q,[.16,.5,.84]),5),round(split(q),3))
if __name__=='__main__':
 for k in modes:summary(k)
