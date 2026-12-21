from archive import *
from times import *
import pandas as pd,numpy as np
a=pd.read_csv('flares.csv').query('sector==95')
def stamp(t):return Time(t+2457000,format='jd').isot+'Z'
run([('match%d.json'%i,'https://archive-api.lco.global/frames/',dict(OBJECT='AU Mic',RLEVEL=91,start=stamp(x-.007-10/1440),end=stamp(x-.006+25/1440),limit=100)) for i,x in enumerate(a.btjd)])
