"""Extract all available Gaia AF2..9 1D windows, including failed fits."""
from window_index import *
import sys
def values(r,s):
    return np.asarray(np.ma.asarray(r[s],dtype=float).filled(np.nan))
def read_pair(key='w02',verbose=False):
    star=next(r for r in rd(P/'targets.csv')if r['key']==key)
    sid=star['b_id']
    requests=rd(N/'requests.csv')
    obs,meta=gather([r for r in rd(P/'queries.csv') if 'EPOCH_ASTROMETRY'in r['url']],[sid])
    obs.update(gather([r for r in requests if 'EPOCH_IMAGE'in r['url']],[sid],D/'windows')[0])
    al,im=obs['ASTROMETRY'],obs['IMAGE']
    assert set(al)==set(im)
    inp=rd(P/'input'/(key+'.csv'))
    def ids(mode):
        return {v['transit_id']for v in inp if v['body']=='B' and v['mode']==mode}
    if verbose:print(key,sid,len(al),len(im),len(ids('agis')),len(ids('standard')),flush=True)
    rows=[];strips=[]
    for j,s in enumerate(sorted(al,key=lambda v:int(v[1]))):
        x=al[s];g=im[s];tid=s[1]
        flags=nflag(x,'ccd_proc_flags')
        used=nflag(x,'used_by_agis_al')
        p=values(x,'centroid_pos_al')
        u,v,e=c=map(lambda k:values(x,k),['obs_time_tcb','scan_pos_angle','centroid_pos_error_al'])
        med=value(x['obs_time_bary_corr'])
        tag=int(tid in ids('standard'))+int(tid in ids('agis'))+int(np.isfinite(p).any())
        q=dict(key=key,ordinal=j,tid=tid,level=tag,n=len(p),finite=np.isfinite(p).sum(),max_used=np.count_nonzero(used==1),
               imclass=g['g_class'],rect=0,row=int(g['ccd_row']),gclass=int(x['g_class']),bary=med,
               epoch=value(g['res_ref_time']),zeta=value(x['zeta']),transit=int(g['transit_proc_flags'])&65535)
        out=images(g,q,list(range(2,10)))
        if verbose and (j<2 or (tag==0 and not any(r['level']==0 for r in rows))):
            for f,name in [(x,'obs_time_tcb'),(x,'centroid_pos_al'),(g,'sample_pos_al'),(g,'scan_pos_angle'),(x,'scan_pos_angle'),(g,'background')]:
                print(name,str(np.ravel(values(f,name))[[0,-1] if len(np.ravel(values(f,name)))>1 else [0]]),flush=True)
            print(q,flush=True)
        q['usable']=len(out)
        w=values(g,'scan_pos_angle');ang=np.ravel(w)
        for k,(start,width,samples)in out.items():
            theta=float(ang[0]if len(ang)==1 else ang[k])
            d=dict(key=key,ordinal=j,tid=tid,level=tag,fov=1+((int(tid)>>15)&3),row=q['row'],j=k,
                used=int(used[k]==1),flag=flags[k],time=u[k],time0=q['epoch'],bary=med,angle=v[k],image_angle=theta,formal=e[k],
                offset=start,width=width,al=p[k],pf=value(x['parallax_factor_al']),cf=values(x,'colour_factor_al')[k],
                sky=values(g,'background')[k],imageflag=nflag(g,'ccd_proc_flags')[k])
            d.update({'p'+str(i):a for i,a in enumerate(samples)})
            strips.append(d)
        rows.append(q)
    save(N/(key+'_transits.csv'),rows)
    save(N/(key+'_images.csv'),strips)
    print('complete',len(rows),len(strips),Counter((r['level'],r['usable'])for r in rows))
if __name__=='__main__':
    for key in sys.argv[1:]:read_pair(key,True)
