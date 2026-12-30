"""Prepare normalized Gaia DR4 epoch pixels, plus separately measured templates.
Run before staging the arrays. The published velocities are diagnostics only.
"""
from kspectrum import *
from astropy.time import Time
F=P/'rvs_control'
keys='w02 w05 w07 w13 w14 w16 w21 w27 w34'.split()
def main():
    F.mkdir(exist_ok=True)
    S0={r['key']:r for r in rd(P/'selection.csv')}
    table=[];info=[];profile={}
    for key in keys:
        sid=S0[key]['a_id'];f=DATA/(key+'RV.vot');v=DATA/(key+'prv.csv')
        for fn,kind,fmt in [(f,'EPOCH_SPECTRUM_RVS','votable'),(v,'EPOCH_PARAMETERS_RVS_SINGLE','csv')]:
            url=f'https://gea.esac.esa.int/data-server/data?ID={sid}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&FORMAT={fmt}&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
            u=meta(fn,url,sid);u.update(label=key,rv='',use='',med_snr='')
            info.append(u)
        t,y,e,m,n,s,sn,g,a=pixels(sid,f)
        rows=rd(v);rv={r['transit_id']:r for r in rows}
        assert len(t)==len(rows)==len(rv) and all(r['source_id']==sid for r in rows)
        tv=t['obs_time_rv'].data.astype(float)
        time=Time(tv+2455197.5,format='jd',scale='tcb').tdb.jd
        j=tv.argsort();meta_table=[]
        for i in j:
            b=t[i];r=rv[str(b['transit_id'])]
            sec=(float(r['obs_time_rv'])-tv[i])*86400.
            assert abs(sec)<45.,(key,sec,b['solution_id'],r['solution_id'])
            rec=dict(key=key,sid=sid,tid=r['transit_id'],BJD_TDB=time[i],tRC=tv[i],offset_s=sec,n=n[i],scale=s[i],snr=sn[i],total=b['combined_ccds'],
                deblend=b['deblended_ccds'],norm=b['normalisation_method'],good=int(g[i]),keep=int(a[i]),valid=int(r['rv_validity_flag']=='true'),
                v=r['radial_velocity'],err=r['radial_velocity_error'],vcor=r['rad_vel_bary_corr'],out=r['rv_outlier_probability'],
                broad=r['vbroad'],bvalid=int(r['vbroad_validity_flag']=='true'),flag=r['outlier_status'],mag=r['grvs_mag'],spectrum_id=b['solution_id'],parameters_id=r['solution_id'])
            table.append(rec);meta_table.append(rec)
        np.savez_compressed(F/f'{key}.npz',y=y[j].astype('f'),e=e[j].astype('f'),mask=m[j],id=t['transit_id'].data[j])
        if key in ['w05','w07','w14','w21','w27']:
            # Rest spectra from independent sources. Permit slow changes
            # in the template velocity by aligning individual visits.
            grid=[];prec=[]
            for i,r in zip(j,meta_table):
                if not (r['keep'] and r['valid'] and r['v']):continue
                use=m[i];v0=float(r['v'])
                y1=np.interp(WL*(1.+v0/C),WL[use],y[i,use])
                grid.append(y1/np.median(y1));prec.append(1./s[i]**2)
            z=np.average(grid,axis=0,weights=prec)
            print(key,len(t),len(grid),[(round(WL[np.argmin(abs(WL-k)+np.where(np.abs(WL-k)<.18,2*z,3))],3))for k in [850.,854.4,866.4]],flush=True)
            profile[key]=z
    for name in ['gl752','gj406']:
        # Return to the zero-velocity grid used in kspectrum.
        profile[name]=template(name,info)[np.argmin(abs(V))]
    np.savez_compressed(F/'library.npz',**profile)
    save(F/'epochs.csv',table);save(F/'sources.csv',info)
    print(len(table),len(info),np.median([r['snr']for r in table if r['key']=='w34']))
if __name__=='__main__':main()
