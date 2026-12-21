exec(open('disk.py').read().split('D=[prep')[0].replace('(sec>3600)','(sec>post*3600)').replace('sec<-600','sec< -pretime*3600'))
out=[]
for pretime,post in [(1/6,1),(1,1),(2,2),(3,3),(1/6,2),(1/6,3)]:
 D=[prep(f) for f in sorted(glob.glob('tess*.fits'))]
 for span in (288,432):
  for mode in ('forward','reverse','tail'):
   k=kernel(0,42)
   if mode=='tail':
    k=np.exp(-np.arange(140)/15);k/=sum(k)
   den=[];num=[];null=[]
   for s,m,signal,mask,F,S,ill in D:
    echo=fftconvolve(signal,k)[:m] if mode!='reverse' else fftconvolve(signal[::-1],k)[:m][::-1]
    H=project(echo,mask,span);Y=project(F,mask,span);w=1/mad(Y[mask])**2
    num.append(H@Y*w);den.append(H@H*w)
    corr=np.fft.ifft(np.fft.fft(Y)*np.conj(np.fft.fft(echo))).real*w
    null.append(corr[rng.integers(288,m-288,30000)])
   out.append([pretime,post,span,mode,sum(num)/sum(den),(sum(sum(null)>=sum(num))+1)/30001,*list(np.array(num)/den)])
a=pd.DataFrame(out,columns='pre post span mode est p s1 s27 s95'.split());a.to_csv('mask_audit.csv',index=False);print(a.round(4).to_string(index=False))
