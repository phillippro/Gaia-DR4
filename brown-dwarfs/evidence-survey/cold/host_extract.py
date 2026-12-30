"""Phase-space controls on brighter wide primaries, including USco 1610.
Preserve native 2D windows. A summed AL view is an extra diagnostic.
"""
from image_pair_extract import *
def image(g,k):
    sam=nflag(g,'n_samp_al');ac=nflag(g,'n_samp_ac')
    gates=nflag(g,'gates')
    if sam.max()>80 or ac.max()>12 or gates[k]!=0:return
    n=int(sam[k]);b=int(ac[k])
    if (n,b)not in [(12,1),(18,1),(18,12)]:return
    shape=nflag(g,'shape_af')
    if b==1 and (len(shape)!=n or not (shape==11).all()):return
    length=np.cumsum((sam*ac)[1:])
    z=array(g,'af19_samples')
    if len(z)!=length[-1] and not(int(g['ccd_row'])==4 and len(z)==length[-2]):return
    buf=z[length[k-2]:length[k-1]]
    if len(buf)!=n*b or not np.isfinite(buf).all():return
    org=array(g,'sample_pos_al')[k]
    delta=array(g,'sample_size_al')[k]
    if not (58.8<delta<59.1) or not np.isfinite(org):return
    plane=buf.reshape(n,b)
    return plane,org,delta
def host(k,t,obs):
    d=rd(P/'input'/(k+'.csv'))
    ids=lambda name:{r['transit_id']for r in d if r['body']=='A'and r['mode']==name}
    c,ag=ids('standard'),ids('agis')
    a,im=obs['ASTROMETRY'],obs['IMAGE']
    sid=t['a_id']
    tags=sorted([i for i in a if i[0]==sid],key=lambda x:int(x[1]))
    assert set(tags)=={i for i in im if i[0]==sid}
    rows=[];meta=[];cube=[];types=Counter()
    for j,s in enumerate(tags):
        x=a[s];g=im[s];tid=s[1]
        ct=nflag(g,'ccd_proc_flags')
        flags=nflag(x,'ccd_proc_flags')
        used=nflag(x,'used_by_agis_al')
        p=values(x,'centroid_pos_al')
        bary=value(x['obs_time_bary_corr'])
        level=int(tid in ag)+int(tid in c)+int(np.isfinite(p).any())
        ang=values(g,'scan_pos_angle').ravel()
        case=dict(tid=tid,level=level,gclass=g['g_class'],row=int(g['ccd_row']),ordinal=j,count=0,clean=0)
        for h in range(2,10):
            raw=image(g,h)
            if raw is None:continue
            z,off,w=raw;n,b=z.shape
            r=dict(key='a'+k[1:],ordinal=j,tid=tid,level=level,fov=1+((int(tid)>>15)&3),row=case['row'],j=h,
                used=int(used[h]==1),flag=flags[h],time=values(x,'obs_time_tcb')[h],time0=value(g['res_ref_time']),
                bary=bary,angle=values(x,'scan_pos_angle')[h],image_angle=ang[0]if len(ang)==1 else ang[h],
                formal=values(x,'centroid_pos_error_al')[h],offset=off,width=w,al=p[h],pf=value(x['parallax_factor_al']),
                cf=values(x,'colour_factor_al')[h],sky=values(g,'background')[h],imageflag=ct[h],length=n,ac=b,
                offset_ac=array(g,'sample_pos_ac')[h],widac=array(g,'sample_size_ac')[h],
                ca=array(g,'shear_term_al')[h],cb=array(g,'shear_term_ac')[h],peak=np.max(z))
            if any(not np.isfinite(r[x])for x in ('time','image_angle','bary','pf','cf','sky')):continue
            r.update({'p'+str(i):v for i,v in enumerate(z.sum(1))})
            r['native']=len(cube) if b>1 else -1
            if b>1:cube.append(z)
            rows.append(r);types[n,b]+=1
            case['count']+=1;case['clean']+=int(ct[h]==0)
        meta.append(case)
    prefix='a'+k[1:]
    if cube:
        np.savez_compressed(N/(prefix+'_planes.npz'),z=np.stack(cube))
    if meta:save(N/(prefix+'_transits.csv'),meta)
    if rows:
        save(N/(prefix+'_images.csv'),rows,list(dict.fromkeys(k for r in rows for k in r)))
    r=dict(key=k,side='A',sid=sid,nall=len(tags),agis=len(ag),clean=len(c),nmatch=sum(bool(x['count'])for x in meta),
         nvalid=sum(bool(x['clean'])for x in meta),nCCD=len(rows),nclear=sum(x['clean']for x in meta),
         cl12=types[12,1],cl18=types[18,1],planes=types[18,12],top=max((r['peak']for r in rows if r['imageflag']==0),default=0.))
    print(r,flush=True)
    return r
def requests(num):
    rows=[rd(N/'hosts.csv')[num]]
    if not (D/'windows'/rows[0]['file']).is_file():
        want=set(rows[0]['ids'].split(','))
        rows=[r for r in rd(N/'host_singles.csv')if r['ids']in want]
        assert len(rows)==len(want)
    return rows
def run(num):
    rows=requests(num)
    only=[i for r in rows for i in r['ids'].split(',')]
    P0=[r for r in rd(P/'queries.csv')if 'EPOCH_ASTROMETRY'in r['url']]
    obs,a=gather(P0,only)
    data,b=gather(rows,only,D/'windows')
    obs.update(data)
    save(N/f'host_files_{num}.csv',b)
    targets={r['key']:r for r in rd(P/'targets.csv')if r['a_id']in only}
    assert len(targets)==len(only)
    out=[host(k,t,obs)for k,t in targets.items()]
    save(N/f'host_n_{num}.csv',out)
if __name__=='__main__':
    for v in sys.argv[1:]:run(int(v))

