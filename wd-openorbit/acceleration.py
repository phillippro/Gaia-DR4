from select_sample import parts
"""Audit the independent WD acceleration list. No extrapolation beyond supplied IDs."""
from pathlib import Path
import pandas as pd,numpy as np
import argparse
def calc(src,oo,nss,out):
    out.mkdir(parents=True,exist_ok=True)
    w=pd.read_csv(src)
    if 'archive_origin' not in w:
        # A frozen sample of just the original 171 single-source records.
        w=w.rename(columns={'source_id':'wd_source_id'})
        w['archive_origin']='nss_acceleration_astro_main'
        w['wd_role']='single_source'

    s=w.query("archive_origin=='nss_acceleration_astro_main' and wd_role=='single_source'").copy()
    s=s.rename(columns={'wd_source_id':'sid'})
    assert s.sid.is_unique and s.sid.dtype==np.int64
    rawcols='sid solution_type ra dec parallax parallax_error distance_pc phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag bp_rp absolute_g_mag high_quality_cmd_wd ruwe tuwe gof significance acceleration_ra acceleration_dec acceleration_ra_error acceleration_dec_error derivative_acceleration_ra derivative_acceleration_dec derivative_acceleration_ra_error derivative_acceleration_dec_error acceleration_total_masyr2 jerk_total_masyr3'.split()
    s[rawcols].rename(columns={'sid':'source_id'}).to_csv(out/'wd_acc_base.csv',index=False)
    print('initial rows',len(w),'unique',w.wd_source_id.nunique(),w.archive_origin.value_counts())
    print('main acc',len(s),s.solution_type.value_counts(),s.high_quality_cmd_wd.value_counts())
    kinds={i:set() for i in s.sid}
    for path in parts(nss,'full_*'):
        tab=pd.read_parquet(path,columns=['source_id','solution_type'])
        for i,z in tab[tab.source_id.isin(kinds.keys())].itertuples(index=False):
            kinds[i].add(z)
    s['types']=['|'.join(sorted(kinds[i])) for i in s.sid]
    s['ast_orbit']=s.types.str.contains('Orbital|AstroSpectro|VIMO')
    s['has_oo']=False
    olist=[]
    for path in sorted(oo.glob('part*.parquet')):
        d=pd.read_parquet(path,columns=['source_id','flag_bits','period','semi_major_axis','parallax_corrected_mas','mass_function_msun'])
        olist.append(d[d.source_id.isin(kinds.keys())].copy())
    o=pd.concat(olist).rename(columns={'source_id':'sid','period':'oo_period','semi_major_axis':'oo_a','flag_bits':'oo_flag'})
    s=s.merge(o,on='sid',how='left',validate='one_to_one')
    s['has_oo']=s.oo_period.notna()
    sel=s[(~s.ast_orbit)&(~s.has_oo)].copy()
    print(pd.crosstab(s.types,s.has_oo),len(sel),sum(sel.high_quality_cmd_wd),sel.solution_type.value_counts())
    print('no OO at all',len(s[~s.has_oo]),'no two or multi row either',len(sel[sel.types=='']))
    print(s[~s.ast_orbit & s.has_oo][['sid','oo_flag','oo_period','mass_function_msun']].to_string(index=False))
    print(sel[['sid','distance_pc','phot_g_mean_mag','significance','acceleration_total_masyr2','high_quality_cmd_wd']].sort_values('significance',ascending=False).head(5).to_string(index=False))
    cols=rawcols[:2]+'types ast_orbit has_oo oo_flag oo_period oo_a mass_function_msun'.split()+rawcols[2:]
    for tab,fn in [(s,'acceleration_audit'),(sel,'acceleration_no_orbit')]:
        tab[cols].rename(columns={'sid':'source_id'}).sort_values('significance',ascending=False).to_csv(out/(fn+'.csv'),index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for col in ['src','oo','nss','out']:p.add_argument(col,type=Path)
    calc(**vars(p.parse_args()))
