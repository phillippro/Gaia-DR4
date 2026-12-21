import numpy as np,pandas as pd
from scipy.special import ndtr
from scipy.optimize import least_squares
p=pd.read_csv('profiles.csv',dtype={'source_id':str,'transit_id':str})
def run(x):
 x=x.dropna(subset=['loss','seconds','error']).copy()
 def obj(a):return (ndtr(a[0]*(x.seconds.to_numpy()-a[1])/a[2])-x.loss.to_numpy())/x.error.to_numpy()
 a=min([least_squares(obj,[sign,mid,6],bounds=([sign-1e-8,-200,.1],[sign+1e-8,200,100])) for sign in [-1,1] for mid in [-10,5,20]],key=lambda a:a.cost)
 x['edge']=ndtr(a.x[0]*(x.seconds-a.x[1])/a.x[2]);x['edge_chi']=2*a.cost
 print(x.source_id.iloc[0],a.x.round(2),round(2*a.cost,2))
 return x
pd.concat([run(x) for _,x in p.groupby('transit_id')]).to_csv('edges.csv',index=False)
