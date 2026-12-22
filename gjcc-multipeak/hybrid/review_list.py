"""Export all 195 supplementary candidates and the forward-check subset with Gaia positions and NSS flags."""
from pathlib import Path
import pandas as pd
from grade import annotate
H=Path(__file__).resolve().parent
def table(f):
    return pd.read_csv(H/f,dtype={'source_id':'int64','region':str},float_precision='round_trip')
def main():
    v=annotate(table('candidate_review.csv'))
    t=table('external/field/selection.csv')
    a=table('nsscheck/per_source.csv')
    z=v.merge(t[['source_id','ra','dec','ruwe','parallax','parallax_error','bp_rp','radial_velocity']],validate='1:1')
    z=z.merge(a[['source_id','any_nss','nss_types','nss_periods','acceleration','core','ast_any','hy_core_5','hy_ast_any_5','spectro','hy_spectro_5','eclipse']],validate='1:1')
    z=z[z.review=='hy_only'].copy()
    assert len(z)==195 and z.priority.sum()==20
    first='source_id ra dec G ruwe priority peak_grade peak_score peak_origin hy_period early_period forward_gain local_limit oo_period native_period_match any_nss nss_types nss_periods'.split()
    z=z[first+[c for c in z if c not in first]]
    z=z.sort_values(['priority','forward_gain'],ascending=False)
    z.to_csv(H/'supplementary.csv',index=False)
    s=z[z.priority]
    s.to_csv(H/'priority20.csv',index=False)
    print(s[['source_id','G','hy_period','early_period','forward_gain','nss_types']].round(3).to_string(index=False))
    print(s[['native_period_match','any_nss','core','ast_any','hy_core_5','hy_ast_any_5','spectro','acceleration']].sum())
if __name__=='__main__':main()
