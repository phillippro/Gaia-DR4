"""Offline regression tests. Uses temporary directories only, never contacts Flatiron."""

import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest
import uuid
from pathlib import Path
from unittest.mock import patch

import dr4_mirror as m
import pyarrow as pa
import pyarrow.parquet as pq

R = "801032"
SID = 4655596290893910272
SAMPLE = Path(__file__).resolve().parent / "pilot_801032"


class MirrorTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        top = Path(temp.name).resolve()
        self.root = top / "archive"
        self.bright = top / "bright"
        self.bright.mkdir()
        self.remote = top / "remote"
        self.files = []
        self.put(
            "a",
            pa.table(
                {
                    "source_id": [SID] * 4 + [SID + 1, SID + 2, SID + 3, SID],
                    "transit_id": [4, 3, 1, 2, 20, 21, 22, 6],
                    "vec": [[0.0, 1.0]] * 8,
                }
            ),
            2,
        )
        self.put(
            "b",
            pa.table({"source_id": [SID], "transit_id": [5], "vec": [[2.0, 3.0]]}),
            2,
        )
        self.put(
            "g",
            pa.table(
                {
                    "source_id": [SID, SID + 1, SID + 2],
                    "phot_g_mean_mag": [17.5, 16.0, None],
                }
            ),
            2,
        )
        self.orig = self.bright / "renamed.parquet"
        shutil.copyfile(self.remote / self.files[0].rel, self.orig)
        self.patcher = patch.object(m, "manifests", return_value={R: self.files})
        self.patcher.start()
        self.addCleanup(self.patcher.stop)

    def put(self, n, t, rg):
        table = m.TABLES[int(n == "g")]
        rel = f"{table}/data/region={R}/sector_001/{n}.parquet"
        p = self.remote / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        pq.write_table(t, p, row_group_size=rg)
        self.files.append(m.Entry(R, rel, m.digest(p)))

    def go(self, cmd="sync", *extra):
        args = [cmd, "--root", str(self.root)]
        if cmd in ("plan", "sync"):
            args += ["--regions", R, "--bright", str(self.bright)]
        if cmd == "sync":
            args += ["--reserve-gb", "0"]
        with (
            contextlib.redirect_stdout(io.StringIO()),
            contextlib.redirect_stderr(io.StringIO()),
        ):
            return m.command(m.parser().parse_args(args + list(extra))) or 0

    def fill(self):
        for e in self.files[1:]:
            shutil.copyfile(self.remote / e.rel, self.bright / Path(e.rel).name)

    def test_renamed_partial_restart_and_stale(self):
        def deliver(e, p):
            p.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(self.remote / e.rel, p)

        with patch.object(m, "get_file", side_effect=deliver) as get:
            self.go("plan")
            before = json.loads((self.root / "plan.json").read_text())
            self.assertEqual(before["counts"], {"bright": 1, "missing": 2})
            part = self.bright / "b.parquet.part"
            part.write_bytes(b"partial")
            self.assertEqual(self.go("sync", "--via", "https"), 3)
            get.assert_not_called()
            part.unlink()
            self.assertEqual(self.go("sync", "--via", "https"), 0)
            self.assertEqual(
                [c.args[0].rel for c in get.call_args_list],
                [e.rel for e in self.files[1:]],
            )
            self.go("sync", "--via", "https")
            self.assertEqual(get.call_count, 2)
            self.assertEqual(
                m.lookup(self.root, [SID, SID], faint_only=True)[
                    "transit_id"
                ].to_pylist(),
                [1, 2, 3, 4, 5, 6],
            )
            self.assertEqual(
                m.lookup(self.root, [SID, SID + 1, SID + 2, SID + 3]).num_rows, 9
            )
            for i in [1, 2, 3, 4]:
                with self.assertRaises(LookupError):
                    m.lookup(self.root, [SID + i], faint_only=True)
            with self.assertRaises(ValueError):
                m.lookup(self.root, [float(SID)])
            self.orig.write_bytes(b"changed")
            with self.assertRaises(ValueError):
                m.lookup(self.root, [SID])
            self.assertEqual(self.go("status"), 3)
            self.go("sync", "--via", "https")
            self.assertEqual(get.call_count, 3)
            self.assertEqual(self.orig.read_bytes(), b"changed")

    def test_verified_copy_and_corrupt_file(self):
        self.fill()
        x = self.bright / "b.parquet"
        x.write_bytes(b"selected rows only")
        os.utime(x, (10, 10))
        self.assertEqual(self.go(), 3)
        self.assertEqual(
            json.loads((self.root / "plan.json").read_text())["counts"]["bad"], 1
        )
        self.assertFalse(m.dbpath(self.root, R).exists())
        self.fill()
        self.assertEqual(self.go("sync", "--copy-reused"), 0)
        self.orig.unlink()
        self.assertEqual(m.lookup(self.root, [SID], columns=["vec"]).num_rows, 6)
        self.assertEqual(self.go("status"), 0)

    def test_globus_mock_and_resume(self):
        destid = str(uuid.uuid4())
        taskid = str(uuid.uuid4())
        args = [
            "sync",
            "--via",
            "globus",
            "--dest-id",
            destid,
            "--dest-path",
            "/incoming",
        ]
        sid = []
        lst = []

        def cli(*cmd):
            if cmd[0] == "ls":
                if cmd[1].startswith(destid):
                    names = [m.marker(self.root)]
                else:
                    names = (
                        ["EpochAstrometry"]
                        if cmd[1].endswith("Astrometry/")
                        else ["Astrometry", "GaiaSource"]
                    )
                return {"DATA": [{"name": n} for n in names]}
            if cmd[0] == "transfer":
                sid.append(cmd[cmd.index("--submission-id") + 1])
                batch = Path(cmd[cmd.index("--batch") + 1])
                if len(sid) == 1:
                    raise RuntimeError("lost acknowledgement")
                for line in batch.read_text().splitlines():
                    src, dest = line.split()
                    lst.append(src)
                    p = self.root / "incoming" / dest
                    p.parent.mkdir(exist_ok=True, parents=True)
                    shutil.copyfile(self.remote / src, p)
                return {"task_id": taskid}
            if cmd[:2] == ("task", "show"):
                return {"status": "SUCCEEDED"}
            raise AssertionError(cmd)

        with (
            patch.object(m, "gjson", side_effect=cli),
            patch.object(m, "globus", return_value="example"),
        ):
            with self.assertRaisesRegex(RuntimeError, "lost acknowledgement"):
                self.go(*args)
            self.assertTrue((self.root / ".mirror" / "pending.json").exists())
            self.assertEqual(self.go(*args), 0)
            self.assertEqual(sid, ["example", "example"])
            self.assertEqual(lst, [e.rel for e in self.files[1:]])
            self.assertEqual(m.lookup(self.root, [SID]).num_rows, 6)

    def test_http_range_and_full_fallback(self):
        e = self.files[0]
        raw = (self.remote / e.rel).read_bytes()
        target = self.root / "t"
        target.parent.mkdir()
        for code in [206, 200]:

            class Response:
                status_code = code
                headers = {
                    "Content-Range": f"bytes 12-{len(raw) - 1}/{len(raw)}",
                    "Content-Length": str(len(raw)),
                }

                def __enter__(self):
                    return self

                def __exit__(self, *a):
                    pass

                def raise_for_status(self):
                    pass

                def iter_content(self, *a):
                    yield raw[12:] if self.status_code == 206 else raw

            target.with_suffix(".part").write_bytes(raw[:12])
            with patch.object(m.requests, "get", return_value=Response()) as get:
                m.get_file(e, target)
                self.assertEqual(get.call_args.kwargs["headers"]["Range"], "bytes=12-")
            self.assertEqual(target.read_bytes(), raw)
            target.unlink()

    def test_packaged_real_sample(self):
        self.files.clear()
        ep = pq.ParquetFile(SAMPLE / "sample_epoch_astrometry.parquet").read()
        gs = pq.ParquetFile(SAMPLE / "sample_gaia_source.parquet").read()
        self.put("e", ep, 23)
        self.put("g", gs, 7)
        for e in self.files:
            shutil.copyfile(self.remote / e.rel, self.bright / Path(e.rel).name)
        self.assertEqual(self.go(), 0)
        ids = ep["source_id"].unique().to_pylist()
        self.assertEqual((len(ids), ep.num_rows), (19, 1242))
        actual = m.lookup(self.root, ids)
        ref = ep.sort_by([("source_id", "ascending"), ("transit_id", "ascending")])
        self.assertEqual(ref.column_names, actual.column_names)
        # Normalize only the NaN equality convention. All fields and arrays are compared.
        for col in ref.column_names:
            self.assertEqual(
                json.dumps(actual[col].to_pylist()),
                json.dumps(ref[col].to_pylist()),
                col,
            )
        # Sample has full nested CCD vectors. Arrow equality treats NaN as unequal on some builds.


if __name__ == "__main__":
    unittest.main(verbosity=2)
