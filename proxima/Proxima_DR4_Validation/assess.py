from summarize import *
for name in ['newcorr31','fullcorr31','testcorr31','testcorr87','testastro31','testrv31','testslow31','teststrong31','testlow31','testhigh31']:
 x,w,d=load(name+'.npz')
 print(name,round(float(d['logZ']),3), round(float(d['err']),3),*[quant(v,w).round(2).tolist() for v in x[:3]])
for name in ['inj_corr','inj_slow','block_corr']:
 f=np.load(name+'.npz');q=f['emp' if name=='block_corr' else 'null'][:,0];i=1000 if name=='block_corr' else 2000
 cut=np.quantile(q[:i],.99)
 print(name,'actual',f['obs'],'null exceed',sum(q>=f['obs'][0]),len(q),'threshold',cut,'validation',sum(q[i:]>cut),len(q)-i)
