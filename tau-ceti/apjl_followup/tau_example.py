"""Write the accepted tau Ceti CCDs with their five-column design.

The small demo uses this table. Its input is the frozen epoch reduction, with
perspective already included in the columns. It can rerun a group deletion
without any copy of the project's upstream pipeline.
"""
from paths import *
import astrometry as ast

def main():
    sid=PILOTS['Tau Ceti'][-1]
    d=ast.epoch(sid)
    v=out('tau_visits')
    assert list(v.transit_id)==list(d.ids.astype(str)) and len(d.ids)==59
    i,j=np.where(d.mask)
    assert len(j)==522
    data=pd.DataFrame(d.x[i,j],columns=['east','north','mu_e','mu_n','pf'])
    data.insert(0,'af_index',j+1)
    data.insert(0,'transit_id',d.ids[i].astype(str))
    data.insert(0,'source_id',sid)
    data['al_mas']=d.y[i,j]
    data['sigma_mas']=d.err[i,j]
    assert np.all(data.sigma_mas>0)
    save('tau_ccd',data,17)
    print('Saved',len(data),'CCDs on',len(v),'visits in',v.group.nunique(),'groups.')
if __name__=='__main__':main()
