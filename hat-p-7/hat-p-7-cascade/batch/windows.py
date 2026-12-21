from analyse import *
def windows(folder):
 a=pd.read_csv(folder+'/screen.csv').sort_values('j')
 a['qc']=D.qc.values.repeat(2)
 a=a[a.qc>=8].copy()
 for _,g in a.groupby(['id','phase']):
  n=int(g.t0.min()/100)
  for k,r in g.iterrows():
   v=np.load(folder+'/s%d.npy'%r.j)[:n]
   assert len(v)>0
   a.loc[k,'common']=n*100
   a.loc[k,'cross10']=int((v[:,5]<10).any())
   a.loc[k,'excite40']=int((v[:,2]>.4).any())
   a.loc[k,'qmin_c']=v[:,5].min()
   a.loc[k,'max_e']=v[:,2].max()
   a.loc[k,'first10']=v[v[:,5]<10,0].min() if r.qc>10 and (v[:,5]<10).any() else np.nan
   a.loc[k,'first40']=v[v[:,2]>.4,0].min() if (v[:,2]>.4).any() else np.nan
 a.to_csv(folder+'/windows.csv',index=False)
 b=pd.DataFrame([paired(a[a.qc>10],'cross10'),paired(a,'excite40')])
 print(folder,b.round(5).to_string(index=False));print(a.common.describe())
 b.to_csv(folder+'/matched.csv',index=False)
 return a
if __name__=='__main__':
 a=windows('main')
 if Path('half/screen.csv').exists():
  b=windows('half');print('agreement', (a[a.qc>10].cross10.values==b[b.qc>10].cross10.values).sum(),(a.excite40.values==b.excite40.values).sum())
