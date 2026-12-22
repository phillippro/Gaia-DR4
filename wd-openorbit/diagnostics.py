"""Compare predictions of a dark companion and a two-WD model. J and W1 are predictions only."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from cooling import grid

def main(root,out):
    gr=grid(root)
    acc=pd.read_csv(out/'wd_acc_base.csv').set_index('source_id')
    screen=pd.read_csv(out/'screen.csv')
    # Read IDs via itertuples, not iterrows.
    res=[]
    for row in screen[screen.dark_Mj < 80].itertuples(index=False):
        def comp(prefix):
            tt=getattr(row,prefix+'_T')
            gg=getattr(row,prefix+'_g')
            model=gr[(gr.atm==getattr(row,prefix+'_atm')) & np.isclose(gr['T'],tt) & np.isclose(gr.g,gg)]
            assert len(model)==1
            return model.iloc[0][['B','G','R','J','W1']].astype(float)
        s=comp('single')
        a=comp('wd1');b=comp('wd2')
        pair=-2.5*np.log10(10**(-.4*a)+10**(-.4*b))
        # Third independent magnitude combination besides G and BP-RP.
        def curve(m):return m.B+m.R-2*m.G
        obs=np.nan
        if row.source_id in acc.index:
            r=acc.loc[row.source_id]
            obs=r.phot_bp_mean_mag+r.phot_rp_mean_mag-2*r.phot_g_mean_mag
        B=row.wd2_m/(row.wd1_m+row.wd2_m)
        Krel=row.Kphot_kms*(row.pair_a0_mas/row.semi_major_axis)/abs(B-row.beta_G)
        res.append(dict(source_id=row.source_id,period_days=row.period,G=row.phot_g_mean_mag,ra=row.ra,dec=row.dec,
            bp_rp_minus_2g_observed=obs,bp_rp_minus_2g_single=curve(s),bp_rp_minus_2g_pair=curve(pair),
            delta_J=pair.J-s.J,delta_W1=pair.W1-s.W1,beta_G=row.beta_G,B_mass=B,K_dark_kms=row.Kphot_kms,
            K_DWD1_kms=B*Krel,K_DWD2_kms=(1-B)*Krel))
    pd.DataFrame(res).to_csv(out/'followup.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,default=Path('observ'))
    p.add_argument('--out',type=Path,default=Path('data'))
    main(**vars(p.parse_args()))
