import fitz,re,numpy as np
d=fitz.open('rvfig.pdf');stream=d[0].read_contents().decode().split('0.8039215686 RG')[1]
x,u,v=np.array(re.findall(r'([\d.]+) ([\d.]+) m\n\1 ([\d.]+) l\n\nS',stream),float).T
t=(x-321.500623)/.07846875+2457000
y=((u+v)/2-285.81356)/.271987775
s=(v-u)/.54397555
a,b,c=np.loadtxt('HAT-P-7_HIRES.dat',skiprows=1).T
i=np.argmin(abs(t[:,None]-a),axis=1)
p=(t-2454954.35826+2.20473545/2)%2.20473545-2.20473545/2
np.savetxt('digit.csv',np.c_[t,y,s,t-a[i],y-b[i],p],delimiter=',',header='BJD,rv,errorbar,dt_near,drv_near,phase_days')
print(len(t));print(np.c_[t-2450000,y,s,t-a[i],y-b[i],p,y+214*np.sin(2*np.pi*p/2.20473545)].round(4)[np.r_[0:8,len(t)-14:len(t)]])
