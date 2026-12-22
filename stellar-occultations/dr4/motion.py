"""Compare measured AL drift to JPL for A and to the shifted short arc for controls."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import spearmanr
from scan_check import evaluate

def run(root=Path('results')):
    rows=[]
    g=pd.read_csv(root/'targets.csv',dtype={'transit_id':str})
    tab=pd.read_csv(root/'joint_ccd.csv')
    jpl=pd.read_csv(root/'external.csv').set_index('star')
    for r in g[g.route!='B'].itertuples():
        d=evaluate(tab,r._asdict())
        if 'slope_mas_s' not in d:continue
        theta=np.deg2rad(r.position_angle_scan)
        pred=d['projected_sso_mas_s']
        if r.route=='A':
            u=jpl.loc[r.star]
            pred=u.jpl_vx_mas_s*np.sin(theta)+u.jpl_vy_mas_s*np.cos(theta)
        d.update(expected_mas_s=pred,route=r.route,reference='JPL' if r.route=='A' else 'shifted_Gaia')
        rows.append(d)
    x=pd.DataFrame(rows)
    x.to_csv(root/'motion.csv',index=False)
    for k,s in x.groupby('route'):
        v=s.expected_mas_s
        y=s.slope_mas_s
        print(k,len(s),'same sign',int((v*y>0).sum()),'Spearman',spearmanr(v,y).statistic,
              'median |slope|',np.median(abs(y)),'median |difference|',np.median(abs(y-v)))
if __name__=='__main__':run()
