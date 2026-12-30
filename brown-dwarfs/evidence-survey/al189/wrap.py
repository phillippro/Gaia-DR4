"""Expose Gaia DATAMODEL_GAIA row metadata to fit_pair's single-source reader.
Keep the original XML, all times, processing flags and measurement bytes unchanged.
"""
from pathlib import Path
import numpy as np
from astropy.io.votable import parse
import hashlib
D=Path(__file__).resolve().parent/'data'
IDS=['4649547357748828672','4649547258951535232']
def table(path):
    tree=parse(str(path));table=tree.get_first_table()
    assert dict((p.name,str(p.value)) for p in table.params)['release']=='Gaia DR4'
    return tree,table.to_table(use_names_over_ids=True)
def wrap(D=D,IDS=IDS):
    for label,sid in zip('AB',IDS):
        path=D/(sid+'_EPOCH_ASTROMETRY.votable')
        s=path.read_bytes()
        tree,t=table(path)
        z=tree.get_timesys_by_id('time_frame')
        assert z.timescale=='TCB' and z.timeorigin==2455197.5 and z.refposition=='BARYCENTER'
        assert np.all(t['source_id']==int(sid))
        cols=['source_id','ra0','dec0'];x=''
        for k in cols:
            assert not np.any(t[k].mask) and len(np.unique(t[k]))==1
            tag='datatype="long"' if k=='source_id' else 'datatype="double" unit="deg"'
            x+='<PARAM '+tag+' name="'+k+'" value="'+str(t[k][0])+'"/>\n'
        assert s.count(b'<TABLE>')==s.count(b'name="obs_time_tcb"')==1
        p=D/(label+'_single.xml')
        f=s.replace(b'<TABLE>',b'<TABLE>\n'+x.encode('ascii')).replace(b'name="obs_time_tcb"',b'name="obs_time_tcb" ref="time_frame"')
        assert f.split(b'<DATA>')[1]==s.split(b'<DATA>')[1]
        p.write_bytes(f)
        tree2,t2=table(p);assert np.all(t2['source_id']==int(sid))
        print(label,sid,len(t),hashlib.sha256(s).hexdigest(),flush=True)
if __name__=='__main__':wrap()
