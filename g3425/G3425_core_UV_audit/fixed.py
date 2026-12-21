exec(open('lines.py').read().split('rows=[];')[0])
h=fits.open('3107532.fits')[0];w=10*h.data[0];s=h.data[1];er=h.data[4]
for l in [4226.728,4383.545,5041.75,5167.321,5172.684,5183.604]:
 m=(abs((w/l-1)*C-12)<8)&(er>0);p=np.exp(-.5*(((w[m]/l-1)*C-12)/2)**2)/er[m]**2;p/=p.sum();r=sum(p*s[m]);se=np.linalg.norm(p*er[m]);u=r+1.645*se
 print(l,round(r,4),round(se,4),round(u/(1-u),4))
