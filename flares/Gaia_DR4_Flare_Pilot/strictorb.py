exec(open('strictmore.py').read().split('allr=[]')[0])
g=d[d.source_id=='4308260876961131264'];s=rows('sb')[0];q=g.quiet.values;y=g.w.values;u=np.deg2rad(g.theta.values);T=(g.t.values-2700)/365.25
X=np.c_[np.sin(u),np.cos(u)];X5=np.c_[X,T[:,None]*X,g.P.values]
h=(1-1/g.ratio.values)[:,None];E=M=2*np.pi*(g.t.values-2739.375-float(s['t_periastron']))/float(s['period']);e=float(s['eccentricity'])
for i in range(25):E=M+e*np.sin(E)
U=np.c_[X*np.cos(E)[:,None],X*np.sin(E)[:,None]]
for xx in [np.c_[X5,U],np.c_[X5,h*X,U]]:
 r=resid(xx,y,q);j=g.flare.values
 print('orbit',r[j],(r[j]-np.median(r[q]))/mad(r[q]),(1+sum(abs(r[q])>=abs(r[j][0])))/(1+q.sum()),mad(r[q]))
