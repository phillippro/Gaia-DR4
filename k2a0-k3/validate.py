from search import *
import search
def validate(sid,B):
 f=glob.glob('fits/'+str(sid)+'_*')[0]
 old=search.load
 t,a,y,s,p=old(f,int(sid));x=np.array([t,a,y,s,p])
 def run(m,harm,label,count=199):
  search.load=lambda *args:x[:,m]
  z=fit(f,count,harm)
  z['test']=label
  return z
 allm=np.ones(len(t),bool)
 res=[run(allm,True,'base',B),run(allm,False,'noH',B)]
 r=np.loadtxt('res/'+str(sid)+'.csv',delimiter=',',skiprows=1)[:,-1]
 res.append(run(np.floor(t)!=np.floor(t[np.argmax(abs(r))]),True,'drop_worst'))
 for j,m in enumerate(np.array_split(np.arange(len(t)),5)):
  res.append(run(~np.isin(np.arange(len(t)),m),True,'drop_block'+str(j)))
 search.load=old
 fit(f,19)
 d=pd.DataFrame(res);d.to_csv(str(sid)+'_tests.csv',index=False);print(d[['test','jointP','amp_mas','deltaBIC','white_fap','fap']].to_string(index=False),flush=True)
if __name__=='__main__':
 for sid in sys.argv[1:]:validate(sid,3999)
