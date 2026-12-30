"""Check the second Gaia source in the close J2325 stellar pair.

Keep secondary-only measurements visible, including truncated windows.
Track them by both transit ID and nearest primary acquisition. Neither
matching epochs nor different source IDs establish independence.
"""
from host_extract import *
from astropy.io.votable import parse
import subprocess,hashlib
SID='1938529473262751232';PRIMARY='1938529473262751360'
def readtab(f,sid):
    a=next(parse(f).iter_tables()).array
    assert set(str(i)for i in a['source_id'])=={sid}
    u={str(r['transit_id']):r for r in a}
    assert len(u)==len(a)
    return u
def run():
    tabs={};spec=[]
    for k in ('IMAGE','ASTROMETRY','PHOTOMETRY'):
        f=D/'surveys'/('aa30_EPOCH_'+k+'.vot')
        url=f'https://gea.esac.esa.int/data-server/data?ID={SID}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_{k}&FORMAT=votable&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
        if not f.exists():
            z=f.with_suffix('.part')
            subprocess.run(['curl','-fL','--max-time','125','--retry','1','-o',str(z),url],check=True)
            assert z.stat().st_size>3000
            z.rename(f)
        tabs[k]=readtab(f,SID)
        spec.append(dict(kind=k,file=f.name,bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),url=url,n=len(tabs[k])))
    im,al,ph=[tabs[k]for k in ('IMAGE','ASTROMETRY','PHOTOMETRY')]
    ref=readtab(D/'windows'/('host_'+PRIMARY+'_IMAGE.vot'),PRIMARY)
    assert len(im)==312 and len(ref)==255 and len(al)==306 and len(ph)==62
    assert not (set(ref)|set(al)|set(ph))-set(im)
    raw={(r['tid'],int(r['j'])):r for r in rd(N/'a30_images.csv')}
    ids=sorted(ref,key=int)
    # The 12 low bits alone are the residual clock, in units of 50 ns.
    def ticks(k,g):
        u=int(g['res_ref_time'])
        assert 0<=u<4096 and (int(k)>>12)&7==int(g['ccd_row'])
        return (((int(k)>>17)&0x000003FFFFFFFFFF)<<12)+u
    t=np.array([ticks(i,ref[i]) for i in ids],np.int64)
    out=[]
    def same(g,h,tag):
        a=values(g,tag);b=values(h,tag)
        return int(a.shape==b.shape and np.array_equal(a,b,equal_nan=True))
    for k,g in sorted(im.items(),key=lambda u:int(u[0])):
        x=al.get(k);p=ph.get(k)
        u=ticks(k,g)
        ix=np.argmin(abs(t-u))
        k0=k if k in ref else ids[ix]
        h=ref[k0]
        m=np.isfinite(values(x,'centroid_pos_al'))if x is not None else np.zeros(10,bool)
        use=nflag(x,'used_by_agis_al')==1 if x is not None else np.zeros(10,bool)
        valid=0;compared=0;diff=[];offset=[]
        for j in range(2,10):
            v=image(g,j)
            if v is None:continue
            valid+=1
            a=raw.get((k,j))
            if a is None:continue
            z=v[0].ravel()
            err=np.max(abs(z-[float(a['p'+str(i)])for i in range(len(z))]))
            diff.append(err);compared+=1;offset.append(v[1]-float(a['offset']))
        shape=nflag(g,'shape_af')
        rec=dict(source_id=SID,tid=k,primary_tid=k0,same=int(k0==k),sep_s=(u-ticks(k0,h))*5.e-8,
                 d_ac_pix=(int(k)&4095)-(int(k0)&4095),fov=1+((int(k)>>15)&3),fov0=1+((int(k0)>>15)&3),
                 primary_row=h['ccd_row'],row=g['ccd_row'],af19_equal=same(g,h,'af19_samples'),sm_equal=same(g,h,'sm_samples'),
                 rectangular=int(np.all(shape==11)),pixels_full=int(sum(shape==11)),shape=' '.join(map(str,shape)),
                 astro=int(x is not None),phot=int(p is not None),g_mag=value(p['g_mag'])if p is not None else '',
                 sm=int(m[0]),af1=int(m[1]),af29=int(sum(m[2:])),agis=int(sum(use)),full=valid,compared=compared,
                 max_d_e=max(diff,default=''),median_origin=np.median(offset)if offset else '',
                 accepted=int(k in al and compared>0))
        out.append(rec)
    save(N/'host_two_sources.csv',spec)
    save(N/'host_two_visits.csv',out)
    result=[]
    for kind,pick in [('shared',lambda r:r['same']and r['astro']),('shared_image_only',lambda r:r['same']and not r['astro']),
                      ('second_only',lambda r:not r['same'])]:
        a=[r for r in out if pick(r)]
        t=[abs(r['sep_s'])for r in a]
        b=dict(group=kind,n=len(a),n_rows=sum(int(r['primary_row']==r['row'])for r in a),median_sec=np.median(t),
               max_sec=max(t),nearest_20s=sum(x<20. for x in t),near_ids=len(set(r['primary_tid']for r in a)))
        b.update({k:sum(int(r[k])for r in a)for k in 'astro phot agis sm af1 af29 rectangular af19_equal sm_equal full compared accepted'.split()})
        b['max_diff']=max((r['max_d_e']for r in a if r['max_d_e']!=''),default='')
        result.append(b)
        print(b,flush=True)
    assert all(r['max_d_e'] in ('',0.)for r in out)
    assert result[2]['agis']==result[2]['af29']==0 and result[0]['agis']==1838
    assert result[0]['compared']==1907 and result[2]['full']==0
    save(N/'host_two_summary.csv',result)
if __name__=='__main__':run()
