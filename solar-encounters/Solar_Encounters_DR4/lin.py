import csv,math
r=[]
for z in csv.reader(open('allExo.csv')):
 try:a,b,c,d=map(float,z[2:6])
 except:continue
 v=4.74047*math.hypot(b,c)/a
 r.append([1000/a*v/math.hypot(v,d),-977.79/a*d/(v*v+d*d),*z])
print(len(set(x[2] for x in r)),len(r))
for x in sorted(r)[:5]:print(x)
with open('dr4_5pc.csv','w') as f:
 w=csv.writer(f);w.writerow('d_pc,t_Myr,source_id,candidate_id,parallax,pmra,pmdec,rv,ruwe'.split(','));w.writerows(x for x in sorted(r) if x[0]<5)
