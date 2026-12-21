exec(open('multi.py').read().split('b=likelihood')[0])
# independent within-mode red component, fixed 1.5s, 0.8 yr length
s=open('multi.py').read().split('def likelihood')[1].split('def report')[0]
s=s[:s.index(' mat=')]+''' K=np.diag(np.ones(len(x)))[None,:,:]*v[:,:,None]+red**2*np.exp(-.5*((x[:,None]-x[None,:])/.8)**2)
 I=np.linalg.inv(K);mat=X.T@I@X; C=np.linalg.inv(mat)
 base=-.5*(np.linalg.slogdet(K)[1]+np.linalg.slogdet(mat)[1]);base[[0,-1]]-=np.log(2)
 M=I-I@X@C@X.T@I
'''+s[s.index(' zero='):]
exec('def likelihood'+s)
for red in [1.5,3.]:
 aa=sum(likelihood(k) for k in ['B','C2','D','D13']);report('red'+str(red),aa)
 np.save('red'+str(red)+'.npy',aa)
pd.DataFrame(rows,columns=['series','data','BFbox','BFbroad','tau95_5.69','BF5.69','BF4.5']).to_csv('red.csv',index=False)
