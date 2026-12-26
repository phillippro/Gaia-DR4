"""Propagate all bright-source directions to epoch J2000 for a Table 1 check."""
from paths import *
def identify():
    h=out('digitization')
    b=inp('bright6')
    hip=pd.read_csv(RAW/'hipmain.tsv',sep='\t',comment='#',skipinitialspace=True)
    hip=hip[hip.HIP.str.isdigit().eq(True)].set_index('HIP')
    hip.index=hip.index.astype(int)
    assert len(hip)==39 and set(hip.index)==set(h.HIP)|{v[0] for v in PILOTS.values()}
    for key in ['RAICRS','DEICRS','pmRA','pmDE','HD']:
        hip[key]=pd.to_numeric(hip[key].str.strip())
    assert (hip.loc[h.HIP,'HD'].values==h.HD.values).all()
    assert not b.source_id.duplicated().any() and b.phot_g_mean_mag.max()<6
    s=b.dropna(subset=['pmra','pmdec']).reset_index(drop=True)
    ra=s.ra-17.5/3600000*s.pmra/np.cos(np.radians(s.dec))
    dec=s.dec-17.5/3600000*s.pmdec
    checks=inp('hipx').set_index('original_ext_source_id')
    lines=[]
    for r in h.itertuples():
        v=hip.loc[r.HIP]
        c=np.cos(np.radians(v.DEICRS))
        hr=v.RAICRS+(2000-1991.25)*v.pmRA/(3.6e6*c)
        hd=v.DEICRS+(2000-1991.25)*v.pmDE/3.6e6
        sep=3600*np.hypot((ra-hr)*c,dec-hd)
        textoff=3600*np.hypot((ra-r.RA2000)*np.cos(np.radians(dec)),dec-r.Dec2000)
        i,j=np.argsort(sep.to_numpy())[:2]
        row=s.iloc[i]
        lines.append(dict(HIP=r.HIP,HD=r.HD,source_id=row.source_id,offset_arcsec=sep[i],printed_J2000_arcsec=textoff[i],next_arcsec=sep[j],
            G=row.phot_g_mean_mag,bp_rp=row.bp_rp,parallax=row.parallax,
            hip_dr3_id=checks.loc[r.HIP,'source_id'] if r.HIP in checks.index else '',
            pms_used=True,complete=r.n==r.got))
    a=pd.DataFrame(lines)
    print('Bright list and sources with PM:',len(b),len(s))
    print(a[(a.printed_J2000_arcsec>1.5)|(a.hip_dr3_id!=a.source_id)].round(4).to_string(index=False))
    print('separations',a.offset_arcsec.max(),a.next_arcsec.min())
    assert (a.hip_dr3_id.isin(['']) | (a.hip_dr3_id==a.source_id)).all()
    print('matches in relevant solution sets')
    for f in ('two_s','oa_m','multi_m','multi_s','win_other','orb_ids','exos'):
        z=inp(f)
        sub=a[['HIP','source_id']].merge(z)
        print(f,len(sub),sub.HIP.tolist(),np.round(sub.period.to_numpy(),3).tolist() if 'period' in sub else '')
    return a
if __name__=='__main__':
    a=identify()
    assert len(a)==a.source_id.nunique()==34 and a.offset_arcsec.max()<2 and a.next_arcsec.min()>30
    assert all(a.set_index('HIP').loc[h,'source_id']==sid for h,sid in GIANTS.items())
    save('identification',a)
