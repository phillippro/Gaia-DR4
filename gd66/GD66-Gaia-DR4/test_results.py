"""Check numerical reproducibility of the archived circular-orbit experiment."""
import pandas as pd
import numpy as np
from astropy.table import Table
from pathlib import Path

root = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(root / (name + '.csv'))

d = Table.read(root / "GD66.xml", format="votable")
assert set(d["source_id"]) == {3446909137068558464}
used = np.array(list(d["used_by_agis_al"]), dtype=bool)
assert used.sum() == 430 and used.any(axis=1).sum() == 49
for mode in ['B','C2','D','D13','M09']:
    table = read(mode)
    assert len(table) == (22 if mode == 'M09' else 36)
    assert (table.sigma_s > 0).all()
np.testing.assert_allclose(read('summary10').iloc[0].BF_box, 0.007164, rtol=.002)
np.testing.assert_allclose(read('red').iloc[-1]['tau95_5.69'],1.583,rtol=.002)
np.testing.assert_allclose(read('recovery').iloc[2].local, .94685, atol=.002)
print('GD 66 regression checks passed')
