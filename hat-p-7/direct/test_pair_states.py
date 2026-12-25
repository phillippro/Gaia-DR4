"""Matched branches must keep their own event records, with censoring distinct from losses."""
from collections import Counter
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

import pair_states as p


def exact_percentiles(effects, pairs):
    """Count ordered resamples of n whole draws using integer multiplicities."""
    weights=Counter(map(int,effects))
    n=len(effects)
    counts=Counter({0:1})
    for _ in range(n):
        updated=Counter()
        for total,number in counts.items():
            for value,weight in weights.items():
                updated[total+value]+=number*weight
        counts=updated
    assert sum(counts.values())==n**n
    def percentile(k):
        # Left quantile of the discrete bootstrap distribution at k/40.
        cumulative=0
        for total,number in sorted(counts.items()):
            cumulative+=number
            if 40*cumulative>=k*n**n:
                return total*100/pairs
    return percentile(1),percentile(39)


class PairedTable(unittest.TestCase):
    def test_archived_intervals_against_exact_whole_draw_resampling(self):
        # Agreement of the Monte Carlo and exact quantiles is specific to these samples.
        z=p.read_table(p.RESULTS/'pairs_2myr.tsv')
        c=p.read_table(p.RESULTS/'agreement_contrasts.tsv')
        rows=c[(c.age==p.AGE)&(c.subset=='all')&c.endpoint.isin(['loss','HJ_at'])]
        self.assertEqual(len(rows),10)
        for r in rows.itertuples():
            with self.subTest(group=r.group,endpoint=r.endpoint):
                x=z[z.group==r.group]
                self.assertEqual(len(x),r.pairs)
                self.assertEqual(x.id.nunique(),r.draws)
                self.assertEqual(set(x.groupby('id').size()),{r.pairs//r.draws})
                def event(b):
                    y=x[f'outcome_{b}']
                    return (y.isin(p.LOSS) if r.endpoint=='loss' else y.str.startswith('hot_')).astype(int)
                effects=(event(1)-event(0)).groupby(x.id).sum()
                if effects.nunique()==1:
                    self.assertTrue(pd.isna(r.lo95_pp) and pd.isna(r.hi95_pp))
                    continue
                expected=exact_percentiles(effects,len(x))
                np.testing.assert_allclose([r.lo95_pp,r.hi95_pp],expected,rtol=0,atol=1e-10)

    def test_classification_distinguishes_loss_cause_and_incomplete_followup(self):
        r=SimpleNamespace(loss=1,HJ_at=0,retro_at=0)
        self.assertEqual(p.state(r,['escape','disruption_A']),'cause_open')
        self.assertEqual(p.state(r,['disruption_c','disruption_c']),'disruption_c')
        with self.assertRaises(AssertionError):
            p.state(r,['active'])
        r.loss=r.HJ_at=r.retro_at=np.nan
        self.assertEqual(p.state(r,[]),'open')
        r.loss,r.HJ_at=0,1
        self.assertEqual(p.state(r,[]),'hot_tilt_open')
        r.retro_at=1
        self.assertEqual(p.state(r,[]),'hot_retrograde')

    def test_join_rejects_mismatched_or_missing_partner(self):
        d=pd.DataFrame(dict(group=['main','main'],id=50,phase=0,age=p.AGE,source=37,qc0=15.5,
                            j=[1,0],B=[1,0],outcome=['escape','other_active'],direct=['escape','other_active'],
                            direct_until_yr=[501000,p.AGE],t_c10=[1000,np.nan],
                            t_e90=[50000,np.nan],t_HJ=np.nan,psi_first=np.nan))
        r=p.join(d).iloc[0]
        self.assertEqual((r.j_0,r.j_1,r.outcome_1),(0,1,'escape'))
        self.assertTrue(np.isnan(r.t_c10_0))
        self.assertEqual(r.t_c10_1,1000)
        for bad in [d.iloc[1:],d.assign(source=[38,37]),d.assign(qc0=[12.,15.5]),d.assign(j=[3,0])]:
            with self.assertRaises(AssertionError):
                p.join(bad)

    def test_agreed_hot_jupiters_and_their_controls(self):
        z=p.read_table(p.RESULTS/'pairs_2myr.tsv')
        self.assertEqual(len(z),480)
        m=z[z.group=='main']
        self.assertEqual(list(m.loc[m.outcome_0=='hot_prograde','j_0']),[20,158])
        self.assertEqual(list(m.loc[m.outcome_1=='hot_prograde','j_1']),[107])
        self.assertTrue(m.loc[m.outcome_0=='hot_prograde','outcome_1'].eq('disruption_A').all())
        self.assertTrue(m.loc[m.outcome_1=='hot_prograde','outcome_0'].eq('disruption_A').all())
        self.assertEqual(int(m[['direct_0','direct_1']].eq('open').sum().sum()),4)
        self.assertFalse(m[['outcome_0','outcome_1']].eq('open').any().any())


if __name__=='__main__':
    unittest.main()
