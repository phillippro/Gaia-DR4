from model import *
for f in glob.glob('*.txt'):
 a=np.loadtxt(f,ndmin=2);print(f,show(a[0,2:]))
 for i in [1,5,0]:
  b=a[a[:,0]==i];print(i,sorted([(int(r[1]),float(round(r[2]-a[0,2],1))) for r in b]))
