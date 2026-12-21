from scan import *
for i in ['4462612140287443840','1688618481786030336','5482551252566796928','2198431172852758656','4107012041007171456']:
 d=pd.read_csv('ast'+i,dtype={'transit_id':str}); f=combine('epoch*.csv'); x=score(f[(f.source_id==i)&f.g_flux.notna()]).merge(d,on='transit_id')
 x['angle']=x.scan_pos_angle.map(lambda a:np.nanmedian(np.fromstring(a[1:-1],sep=','))%180)
 x[['source_id_x','transit_id','g_obs_time','depth','angle','z','blended','multipeak']].to_csv('angle'+i+'.csv',index=False)
 print(i,x.nlargest(7,'depth')[['g_obs_time','depth','angle','blended','multipeak']].round(3).to_string(index=False))
