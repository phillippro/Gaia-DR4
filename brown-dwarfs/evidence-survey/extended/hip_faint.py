"""Install the G > 8.5 frame for G 239-25 as a dedicated run.
Reconstruct and check both stored reference transformations first.
"""
from anchors_data import *
def make():
    frame_ref=json.loads(frame.read_text())
    ga=a.CATA[ll.SYSTEMS['g239']['a_id']]
    assert float(ga['phot_g_mean_mag'])>8.5
    T=matrix(*np.deg2rad(ll.qrow(ga,'ra','dec')))
    B=np.array([T[1],-T[0]])
    rows=[r for r in read(I/'hip.csv') if r['key']=='g239']
    for r in rows:
        dt,u,v,z,pf=ll.qrow(r,'year','u','v','uncal','pf')
        def adjust(label):
            f=frame_ref[label];pos=B@f['orientation_mas'];spin=B@f['spin_masyr']
            return z-np.dot([u,v],pos+dt*spin)-pf*f['plx_offset']
        assert abs(adjust('all')-float(r['global_y']))<1.e-8
        assert abs(adjust('mid')-float(r['y']))<1.e-8
        r['y']=adjust('faint')
    write(I/'hip_faint.csv',rows)
if __name__=='__main__':make()
