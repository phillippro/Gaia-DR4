import pandas as pd,io,numpy as np
d=pd.read_csv(io.StringIO(open('vizier.cfa.harvard.edu').read().split('#Table')[1].split('\nBJD')[1].split('\n',3)[-1]),sep='\t',header=None,comment='#',dtype=float,na_values=['        ','         '],skipinitialspace=True)
print(d.groupby(10)[[0,1,2,3]].agg(['size','min','max','std','median']).to_string())
print(d.isna().sum())
np.savetxt('modern.txt',np.c_[d[0]-7936.875,d[1],d[2],d[10],d[3],d[5],d[7]])
