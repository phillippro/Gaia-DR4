"""The first 192 figure labels are a separate cohort, never substituted for raw states."""
from pathlib import Path
import tempfile
import unittest

import numpy as np

import analyse
import audit
import historical as h


class Earlier(unittest.TestCase):
    def test_cell_order_and_rejection_of_ambiguous_colour(self):
        # Simulate flat cells and white separators of the same dimensions.
        names=list(h.NAMES)
        palette=['#%06x'%i for i in range(len(names))]
        grid=np.full((8*74,24*65,3),255,dtype=np.uint8)
        for col in range(24):
            for row in range(8):
                grid[74*row:74*row+70,65*col:65*col+62]=[0,0,(8*col+row)%7]
        table=h.read_cells(grid,names,palette)
        self.assertEqual(list(table.j),list(range(192)))
        for r in table.itertuples():
            self.assertEqual(r.status,names[(8*(r.id-50)+4*r.B+r.phase)%7])
        grid[35,30]=[1,1,1]
        with self.assertRaises(AssertionError):
            h.read_cells(grid,names,palette)

    def test_figures_must_match_printed_identifiers_and_totals(self):
        x=analyse.read_table(h.LABELS)
        h.validate(x)
        x.loc[[27,29],'status']=x.loc[[29,27],'status'].to_numpy()
        with self.assertRaises(AssertionError):
            h.validate(x)

    def test_paired_contrasts_of_previous_experiment(self):
        with tempfile.TemporaryDirectory() as tmp:
            z=h.run(Path(tmp))
            self.assertEqual(audit.verify_earlier(Path(tmp)),192)
            stops=z[z.endpoint=='other_stop'].set_index('subset')
            self.assertEqual(stops.loc['qc0_gt10',['without','with_B']].tolist(),[0,15])
            self.assertEqual(stops.loc['qc0_le10',['without','with_B']].tolist(),[36,36])
            hits=z[z.endpoint=='HJ'].set_index('subset')
            self.assertEqual(hits.loc['qc0_gt10',['without','with_B']].tolist(),[0,3])
            self.assertEqual(hits.loc['qc0_le10',['without','with_B']].tolist(),[3,0])


if __name__=='__main__':
    unittest.main()
