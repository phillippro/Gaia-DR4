"""Check the cap against the published Slurm extract, including incomplete records."""
from contextlib import redirect_stdout
import csv
import io
from pathlib import Path
import tempfile
import unittest

import audit


class Accounting(unittest.TestCase):
    def setUp(self):
        path=audit.a.RESULTS/'sacct.psv'
        self.rows=list(csv.reader(path.read_text().splitlines(),delimiter='|'))

    def measure(self,rows,release=False):
        with tempfile.TemporaryDirectory() as tmp,redirect_stdout(io.StringIO()):
            directory=Path(tmp)
            path=directory/'sacct.psv'
            with path.open('w') as f:
                csv.writer(f,delimiter='|',lineterminator='\n').writerows(rows)
            return audit.ledger(directory) if release else audit.allocation(path)

    def test_time_limits_only_replace_unconfirmed_durations(self):
        r=self.measure(self.rows)
        closed=[x for x in self.rows if x[1]=='COMPLETED']
        upper=sum(int(x[4]) for x in closed)+sum(60*int(x[5]) for x in self.rows if x[1]!='COMPLETED')
        self.assertEqual(r['completed_tasks'],len(closed))
        self.assertEqual(r['allocation_upper_core_seconds'],upper)
        self.assertLessEqual(upper,300*3600)
        self.assertTrue(r['final_accounting'])
        self.assertEqual((r['tasks'],r['completed_tasks']),(1396,1396))
        self.assertEqual(r['elapsed_core_seconds'],upper)
        self.assertEqual(upper,1071982)

    def test_partial_task_is_reserved_but_cannot_certify_a_release(self):
        first=self.rows[0].copy()
        first[1],first[8]='RUNNING','Unknown'
        partial=[first]+self.rows[1:]
        r=self.measure(partial)
        self.assertFalse(r['final_accounting'])
        self.assertIsNone(r['elapsed_core_hours'])
        self.assertEqual(r['allocation_upper_core_seconds'],1071982-int(first[4])+int(first[5])*60)
        with self.assertRaises(AssertionError):
            self.measure(partial,release=True)

    def test_unlisted_or_missing_task_blocks_release(self):
        with self.assertRaises(AssertionError):
            self.measure(self.rows[1:])
        first=self.rows[0].copy()
        first[0]='unlisted'
        with self.assertRaises(AssertionError):
            self.measure([first]+self.rows)

    def test_wrong_elapsed_seconds_or_status_blocks_release(self):
        for i,val in [(2,'1'),(1,'FAILED'),(6,'1:0'),(3,'2'),(8,'2026-12-23T21:15:09')]:
            with self.subTest(field=i):
                first=self.rows[0].copy()
                first[i]=val
                with self.assertRaises(AssertionError):
                    self.measure([first]+self.rows[1:])


if __name__=='__main__':
    unittest.main()
