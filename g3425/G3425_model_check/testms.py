from expanded import *
import sys
output=[]
for s,uneq,sys in [('msms',False,False),('msms',True,False),('msms',False,True),('mix',False,False),('dark',False,False)]:
 for cali in ['rc','qso']:
  for uv in ([False,True] if s!='dark' and not (sys or uneq) else [s!='dark']):
   df=singlecase(-.12,s,cali,uv,detail=True,unequal=uneq,syst=sys)
   w=df.sort_values('score').iloc[0]
   output.append(w);print(s,uneq,sys,cali,uv,*[round(w[j],3) for j in ['score','m1','m2','m_ms','m4','m_dark','t','t_ms','f','UV','z','pi','C_pen']],flush=True)
   pd.DataFrame(output).to_csv('expanded.csv',index=False)
