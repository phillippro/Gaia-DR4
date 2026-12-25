"""A second wall-time window must pick up both kinds of saved continuation."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import local_follow as lf


class ResumeWindow(unittest.TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        base=Path(tmp.name)
        raw=patch.object(lf,'RAW',base)
        raw.start()
        self.addCleanup(raw.stop)
        self.series=base/'continuations/full_111_check_32.tsv'
        self.state=base/'runs/bridgefull32/111/latest.tsv'
        guard=base/'export/anchors/full_111_guard32.txt'
        for f in (self.series,self.state,guard):
            f.parent.mkdir(parents=True)
        (base/'logs').mkdir()
        guard.touch()

    def split(self,reason,yr):
        self.series.write_text(f'reason\tyr\n{reason}\t{yr}\n')

    def bridge(self,state,reason,yr):
        self.state.write_text(f'j\tgr\tstate\treason\tyr\n111\t1\t{state}\t{reason}\t{yr}\n')

    def resume(self,advance=None):
        with patch.object(lf.subprocess,'run',side_effect=advance) as run, redirect_stdout(StringIO()):
            lf.integrate(['111/32'],1,60)
        return [call.args[0] for call in run.call_args_list]

    def test_interrupted_split_after_first_age(self):
        self.split('budget',1555000)
        calls=self.resume(lambda *a,**kw:self.split('end',2000000))
        self.assertEqual(len(calls),1)
        self.assertTrue(calls[0][0].endswith('fixed4/compact'))
        self.assertEqual(calls[0][3],'2000000')
        self.assertFalse(self.resume())

    def test_interrupted_ias_after_guard(self):
        self.split('guard_b',1661240)
        self.bridge('active','budget',1662000)
        calls=self.resume(lambda *a,**kw:self.bridge('disruption_A','terminal',1664500))
        self.assertEqual(len(calls),1)
        self.assertTrue(calls[0][0].endswith('/direct'))
        self.assertEqual(calls[0][3],'2000000')
        self.assertFalse(self.resume())

    def test_before_first_age_visits_both_milestones(self):
        self.split('budget',990000)
        calls=self.resume(lambda cmd,**kw:self.split('end',int(cmd[3])))
        self.assertEqual([c[3] for c in calls],['1000000','2000000'])

    def test_expired_wall_window_does_not_launch_an_integration(self):
        self.split('budget',1200000)
        with patch.object(lf.subprocess,'run') as run, redirect_stdout(StringIO()):
            lf.integrate(['111/32'],1,1)
        run.assert_not_called()


if __name__=='__main__':
    unittest.main()
