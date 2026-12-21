exec(open('analyze.py').read().split('out=[]')[0])
d=pd.read_csv('extension/strict.csv',dtype={'source_id':str,'tid':str})
v=pd.read_csv('flare_nss.csv',dtype={'source_id':str});d=d[d.source_id=='5566155226229740032'].copy()
allr=[]
for s,g in d.groupby('source_id'):
 q=g.quiet.values;y=g.w.values;u=np.deg2rad(g.theta.values);T=(g.t.values-2700)/365.25
 X=np.c_[np.sin(u),np.cos(u)];X5=np.c_[X,T[:,None]*X,g.P.values];X7=np.c_[X5,T[:,None]**2*X]
 h=(1-1/g.ratio.values)[:,None]
 for k,xx in [('v',np.c_[X5,h*X]),('av',np.c_[X7,h*X]),('lv',np.c_[X5,h*X,h*T[:,None]*X])]:
  r=resid(xx,y,q);g['r'+k]=r;g['Z'+k]=(r-np.median(r[q]))/mad(r[q]);g['p'+k]=[(1+sum(abs(r[q])>=abs(rr)))/(1+q.sum()) for rr in r]
 if s.startswith('430'):
  print('flux ratio range',min(g.ratio[q]),max(g.ratio[q]),'models',fit(np.c_[X5,h*X],y,q))
  print(g.sort_values('t').head(7)[['t','theta','ratio','r5','rv','Z5','Zv']])
 allr.append(g)
dd=pd.concat(allr);dd.to_csv('ext_test.csv',index=False)
print(dd[dd.flare][['source_id','t','r5','Z5','rv','Zv','pv','Zav','Zlv']].round(3).to_string(index=False))
