"""Verify the raw astrometry by a second query and merge photometry by
(source_id, transit_id). Keep the time/flag/weight table fixed on disk.
"""
from epochs import *
from urllib.parse import urlparse,parse_qs
def main():
    raw=cache()
    checks=defaultdict(Counter);flux=defaultdict(dict);done=set();rec=[]
    fields='obs_time_tcb centroid_pos_al centroid_pos_error_al scan_pos_angle colour_factor_al used_by_agis_al ccd_proc_flags'.split()
    for r in rd(P/'queries.csv'):
        f=D/r['file'];uri=r['url']
        params=parse_qs(urlparse(uri).query)
        ids=set(params['ID'][0].split(','))
        kind=params['RETRIEVAL_TYPE'][0]
        tree=parse(str(f));a=tree.get_first_table()
        assert dict((p.name,str(p.value))for p in a.params)['release']=='Gaia DR4'
        tab=a.to_table(use_names_over_ids=True)
        t=tree.get_timesys_by_id('time_frame')
        assert t.timescale=='TCB' and t.timeorigin==2455197.5 and t.refposition=='BARYCENTER'
        assert set(map(str,tab['source_id']))<=ids
        rec.append(dict(**r,sha256=sha(f),n=len(tab),size=f.stat().st_size))
        if kind=='EPOCH_PHOTOMETRY':
            for z in tab:
                j=str(z['source_id']);v=int(z['transit_id'])
                assert v not in flux[j]
                flux[j][v]={}
                for fil in ('g','bp','rp'):
                    for x in ['mag','flux','flux_error']:
                        k=fil+'_'+x
                        value=z[k]
                        if not np.ma.is_masked(value):flux[j][v][k]=float(value)
            continue
        assert kind=='EPOCH_ASTROMETRY'
        for j in ids:
            q=tab[np.asarray(tab['source_id'])==int(j)]
            assert j not in done and len(q)==len(raw[j]),(j,len(q),len(raw[j]))
            done.add(j);d=checks[j]
            assert {int(v)for v in q['transit_id']}==set(raw[j])
            pp=[raw[j][int(v)]for v in q['transit_id']]
            w0=(np.array([arr(z['used_by_agis_al'])for z in pp])==1).any(1)
            for k in ('ra0','dec0','parallax_factor_al','obs_time_bary_corr','blended','multipeak'):
                x=np.array([token(w[k]) for w in pp]);v=np.asarray(q[k],float)
                np.testing.assert_allclose(v,x,atol=5.e-8,rtol=1.e-7)
                assert np.array_equal(np.isfinite(v),np.isfinite(x))
                d[k]=np.nanmax(np.abs(v-x))
                if not np.isfinite(v).all():
                    assert not w0[np.logical_not(np.isfinite(v))].any(),(k,j)
            w=np.array([arr(z['used_by_agis_al']) for z in pp])==1
            for k in fields:
                y=np.array([arr(z[k]) for z in pp])
                x=np.stack([np.ma.asarray(z,float).filled(np.nan) for z in q[k]])
                if k=='used_by_agis_al':
                    assert np.array_equal(w,x==1)
                else:np.testing.assert_allclose(x[w],y[w],rtol=1.e-7,atol=2.e-6,equal_nan=True)
                d[k]=np.nanmax(abs(x[w]-y[w]))
            d['n_raw']=len(pp);d['n_ccd_used']=int(w.sum())
            print(keys[j],d['n_raw'],d['centroid_pos_al'],flush=True)
    assert done==set(keys)
    join=[];audit=[]
    for sid in keys:
        k=keys[sid]
        overlap=set(raw[sid])&set(flux[sid])
        for v in sorted(overlap):
            tr=flux[sid][v]
            if 'g_flux' not in tr:continue
            join.append(dict(key=k[:-1],body=k[-1].upper(),source_id=sid,transit_id=v,
                 **{x:tr.get(x,'') for x in ('g_flux','g_flux_error','g_mag','bp_flux','bp_flux_error','rp_flux','rp_flux_error')}))
        audit.append(dict(key=k[:-1],body=k[-1].upper(),source_id=sid,**checks[sid],phot=len(flux[sid]),matched=len(overlap)))
    assert len(join)==len(set((v['source_id'],v['transit_id'])for v in join))
    save(P/'raw_check.csv',audit);save(P/'raw_sources.csv',rec);save(I/'flux.csv',join)
    print(len(done),len(flux),len(join))
if __name__=='__main__':main()
