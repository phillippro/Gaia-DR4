"""Assign a follow-up category, not a detection probability, to each refit."""
import numpy as np,pandas as pd
def read(f):return pd.read_csv(f+'.csv',dtype={'source_id':str})
def main():
    d=read('fits')
    n=read('catalogues/nss')
    oo=read('catalogues/openorbit').set_index('source_id')
    rv=read('rv_delete')
    geo=read('systematics').set_index('source_id')
    rows=[]
    for r in d.itertuples():
        s=r.source_id; g=geo.loc[s]; cat=n[n.source_id==s]
        warn=[]
        tests=rv.loc[(rv.source_id==s)&rv.test.isin(['year','gap4d'])]
        robust=tests.lnB_rv.min()
        paired=any(cat.table=='nss_resolved_pair')
        if paired:warn.append('resolved neighbour')
        loose=any(cat.gof>10)
        if loose:warn.append('NSS GoF>10')
        scan=g.nuisance_gain>6*np.log(g.n)+10
        if scan:warn.append('scan or FoV terms')
        deg=g.controlled_gain<.3*g.corrected_gain
        if deg:warn.append('scan degeneracy')
        if r.lnB_ast<10:warn.append('weaker astrometry')
        if r.prob_long<.95:warn.append('shorter modes')
        if r.lnB_rv>5 and robust<0:warn.append('RV block leverage')
        if r.P50_cap50yr_d<.75*r.P50_d:warn.append('upper prior')
        if r.lnB_ast>=10 and r.lnB_rv>5 and robust>5:group='V'
        elif paired:group='B'
        elif scan or deg or loose:group='G'
        elif r.lnB_ast<10:group='W'
        elif r.prob_long<.95 or 'RV block leverage' in warn:group='T'
        else:group='A'
        note=dict(V='Prioritize repeat RV and imaging',A='Astrometric arc, period open',B='Model resolved neighbour',G='Review scan geometry and residuals',W='Recheck noise model',T='Test alternative periods or RV groups')[group]
        rows.append(dict(idx=r.idx,source_id=s,group=group,assessment=note,flags=' | '.join(warn),
          nss=' | '.join(cat.solution_type.dropna().tolist()),openorbit=int(oo.loc[s].matched),
          al=r.n_al,rv=r.used_rv,lnB_ast=r.lnB_ast,lnB_rv=r.lnB_rv if r.used_rv else np.nan,
          min_lnB_rv=robust,vs_arc=r.dlnB_arc,P16_d=r.P16_d,P50_d=r.P50_d,P84_d=r.P84_d,
          p_over_span=r.prob_long,p_over_3344=r.prob_beyond_old,p_within5pct=r.prob_old5,heldout_gain=g.cv_gain))
    out=pd.DataFrame(rows);out.to_csv('targets.csv',index=False,float_format='%.8g')
    for k,g in out.groupby('group'):print(k,len(g),g.idx.tolist())
if __name__=='__main__':main()
