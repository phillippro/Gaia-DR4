"""Check the 12-digit tidal-lag serialization on copies of the selected-pair data."""
import gzip
from pathlib import Path
import shutil
import tempfile
import unittest

import audit
import from_start


class LagSerialization(unittest.TestCase):
    def test_only_the_post_run_readback_check_changed(self):
        root=from_start.HERE
        before=(root/'validation/from_start.original.py').read_text()
        after=(root/'from_start.py').read_text()
        leading="        assert math.isclose(1./(2.*motion*q),v.tau_A,rel_tol=1.e-13)"
        left,right=before.split(leading)
        self.assertTrue(after.startswith(left) and after.endswith(right))
        self.assertEqual(after[len(left):-len(right)].count('assert '),2)

    def test_raw_lags_must_match_both_roundings(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            for f in ['start_records.tsv.gz','start_events.tsv.gz','start_bodies.tsv.gz',
                      'full_snapshots.tsv.gz','retro10_snapshots.tsv.gz','start_build.json','draw65.tsv']:
                shutil.copyfile(from_start.analyse.RESULTS/f,folder/f)
            result=from_start.run(folder)
            self.assertEqual(len(result),12)
            self.assertEqual(audit.verify_from_start(folder)['all_fields_equal'],4)
            record=folder/'start_records.tsv.gz'
            raw=gzip.decompress(record.read_bytes())
            # Change a last digit for *both* bodies to preserve their ratio.
            # The independent check against mean motion must still reject it.
            old=b'\t3.40399608636e-08\t3.40399608636e-05\t'
            self.assertIn(old,raw)
            bad=raw.replace(old,old.replace(b'636e',b'637e'))
            self.assertNotEqual(bad,raw)
            record.write_bytes(gzip.compress(bad))
            with self.assertRaises(AssertionError):
                from_start.run(folder)


if __name__=='__main__':
    unittest.main()
