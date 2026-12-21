import csv
d={}
for name,field in [('hosts5.csv','dr4_id'),('dr4_5pc.csv','source_id')]:
 for r in csv.DictReader(open(name)):
  z=d.setdefault(r[field],[r[field],r['d_pc'],r['t_Myr'],'','',''])
  if field=='dr4_id':z[3:5]=[r['host'],r['planets']]
  else:z[5]=r['candidate_id']
with open('targets40.csv','w') as f:
 w=csv.writer(f);w.writerow('source_id,d_lin_pc,t_lin_Myr,host,archive_planets,DR4_candidate'.split(','));w.writerows(sorted(d.values(),key=lambda z:float(z[1])))
