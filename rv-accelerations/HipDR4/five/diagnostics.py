"""Physical parameters, angular modes, historical RV predictions, and selection checks."""
import pandas as pd, numpy as np
from posterior import get,weight,orbit,col,assess,velocity,data,quant
from pathlib import Path
from scipy.special import logsumexp
from geometry import companion

def main():
 a=get('calibrated',62350,'single')
 w=weight(a)
 vals=[]
 def save(key,x,w=w):
  d=dict(name=key)
  col(d,'v',np.asarray(x),w,True)
  vals.append(d)
 save('a_au',np.cbrt(a.M1*(1+a.q)*a.P**2))
 for key in ['omega','M0','node']:
  v=a[key].values
  ref=np.angle(w@np.exp(1j*v))%(2*np.pi)
  save(key+'_deg',np.degrees(((v-ref+np.pi)%(2*np.pi)-np.pi)+ref))
 save('Tperi_nearest_2017p5',2017.5-((a.M0+np.pi)%(2*np.pi)-np.pi)/(2*np.pi)*a.P)
 u,v=companion(orbit(a),a.M1.values,a.q.values,a.parallax.values,2027.25)
 save('rho_2027p25_mas',np.hypot(u,v))
 for k in ['single','double']:
  b=get('calibrated',62350,k);ww=weight(b)
  for key in ['P','inner_P']:
   if key not in b:continue
   print(k,key,'6.5-9 yr probability',ww@b[key].between(6.5,9).values)
  if k=='double':
   print(k,'either 6.5-9 yr',ww@(b.P.between(6.5,9)|b.inner_P.between(6.5,9)).values)
   m=b.M1.values*1047.3486
   print('any planet within range',ww@((b.P.between(6.5,9)&(m*b.q<13))|(b.inner_P.between(6.5,9)&(m*b.q_in<13))).values)
   print('two above 1 Mj',ww@((m*b.q>1)&(m*b.q_in>1)).values)
 for h in [62350,70253]:
  s=get('chains',h,'single')
  for k in ['cal','free','sophie','jitter']:
   L=assess(h,orbit(s),k)
   v=weight(s,L)
   print(h,k,'predictive lnB vs flat',np.log(weight(s)@np.exp(L)),'importance N',1/(v@v))
 t,v,s,groups=data(62350)
 for name,g,k in [('pre','chains','single'),('post','calibrated','single'),('7.33','windows','w0'),('5.81','windows','w1')]:
  b=get(g,62350,k)
  rv=velocity(orbit(b),t)
  base=rv[:,groups=='S'].mean(axis=1)
  for j in [0,-1]:
   save('delta_'+groups[j]+'_vs_S_'+name,rv[:,j]-base,weight(b))
 from scipy.stats import t as student
 from scipy.optimize import brentq
 u=np.load('input/62350.npz');df=25+len(u['al'])-u['Q'].shape[1]-1
 par={'name':'marginal_parallax_mas'}
 for label,pr in zip(['v2','v16','v50','v84','v98'],[.025,.16,.5,.84,.975]):
  par[label]=brentq(lambda x:w@student.cdf((x-a.parallax.values)/a.eparallax.values,df)-pr,0,30)
 vals.append(par)
 t=pd.DataFrame(vals)
 print(t.round(3).to_string(index=False))
 t.to_csv('tables/hip62350_detail.csv',index=False,float_format='%.8g')

if __name__=='__main__':main()
