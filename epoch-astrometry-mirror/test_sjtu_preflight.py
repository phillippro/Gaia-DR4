"""Offline integration tests. Real Parquet input, fake Globus and tiny sky."""

import contextlib
import io
import json
import shutil
import tempfile
import unittest
import uuid
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pyarrow as pa
import pyarrow.parquet as pq

import dr4_mirror as m
import sjtu_preflight as gate

R = gate.PREFERRED
S = "801033"
SAMPLE = Path(__file__).resolve().parent / "pilot_801032"


class AcceptanceTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        base = Path(directory.name).resolve()
        self.root = base / "mirror"
        self.bright = base / "bright"
        self.source = base / "flatiron"
        self.root.mkdir()
        self.bright.mkdir()
        self.groups = {R: [], S: []}
        self.tasks = {}
        self.submitted = []
        self.dst = str(uuid.uuid4())
        self.free = 80 * 10**12
        self.mapped = True
        self.damaged = False
        self.overrides = {}
        self.lost = False
        self.lost_bulk = False
        for k, name in enumerate(
            ["sample_epoch_astrometry.parquet", "sample_gaia_source.parquet"]
        ):
            self.add(R, k, pq.ParquetFile(SAMPLE / name).read())
        other = int(m.region_info(S)["source_id_min"]) + 1
        self.add(
            S,
            0,
            pa.table(
                {
                    "source_id": [other],
                    "transit_id": [4],
                    "obs_time_tcb": [1.0],
                    "centroid_pos_al": [[3.0]],
                }
            ),
        )
        self.add(S, 1, pa.table({"source_id": [other], "phot_g_mean_mag": [18.2]}))
        self.orig = self.copy(self.groups[R][0])
        for mock in [
            patch.object(m, "manifests", return_value=self.groups),
            patch.object(m, "PIN", {"ep": ("x", 2), "source": ("y", 2)}),
            patch.object(m, "globus", return_value="offline"),
            patch.object(m, "gjson", side_effect=self.globus),
            patch.object(
                shutil,
                "disk_usage",
                side_effect=lambda _: SimpleNamespace(free=self.free),
            ),
        ]:
            mock.start()
            self.addCleanup(mock.stop)

    def add(self, r, k, t):
        rel = f"{m.TABLES[k]}/data/region={r}/sector_001/file_{r}_{k}.parquet"
        path = self.source / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        pq.write_table(t, path, row_group_size=100)
        self.groups[r].append(m.Entry(r, rel, m.digest(path)))

    def copy(self, e):
        f = self.bright / Path(e.rel).name
        shutil.copyfile(self.source / e.rel, f)
        return f

    def globus(self, *cmd):
        if cmd[0] == "ls":
            if cmd[1].startswith(self.dst):
                names = [m.marker(self.root)] if self.mapped else []
            else:
                names = (
                    ["EpochAstrometry"]
                    if cmd[1].endswith("Astrometry/")
                    else ["Astrometry", "GaiaSource"]
                )
            return {"DATA": [{"name": n} for n in names]}
        if cmd[0] == "transfer":
            sid = cmd[cmd.index("--submission-id") + 1]
            batch = Path(cmd[cmd.index("--batch") + 1])
            paths = batch.read_text().splitlines()
            is_bulk = f"region={S}" in paths[0]
            self.submitted.append((sid, paths))
            if self.lost or (is_bulk and self.lost_bulk):
                raise TimeoutError("lost acknowledgement")
            size = 0
            for row in paths:
                src, dst = row.split()
                target = self.root / "incoming" / dst
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(self.source / src, target)
                size += target.stat().st_size
                if self.damaged:
                    target.write_bytes(b"bad")
            task_id = str(uuid.uuid4())
            self.tasks[task_id] = dict(
                task_id=task_id,
                type="TRANSFER",
                status="SUCCEEDED",
                source_endpoint_id=m.COLLECTION,
                destination_endpoint_id=self.dst,
                bytes_transferred=size,
                files_transferred=len(paths),
                files_skipped=0,
                request_time="2026-01-02T00:00:00+00:00",
                completion_time="2026-01-02T00:00:02+00:00",
            )
            return {"task_id": task_id}
        if cmd[:2] == ("task", "show"):
            return {**self.tasks[cmd[2]], **self.overrides}
        raise AssertionError(cmd)

    def go(self, *args, rc=0):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            code = gate.main(
                [
                    "--root",
                    str(self.root),
                    "--bright",
                    str(self.bright),
                    "--dest-id",
                    self.dst,
                    "--dest-path",
                    "/incoming",
                    *args,
                ]
            )
        self.assertEqual(code, rc, buf.getvalue())
        info = json.loads((self.root / gate.REPORT).read_text())
        if rc:
            self.assertFalse(m.dbpath(self.root, S).exists())
        return info

    def test_pilot_then_bulk_reuses_receipt(self):
        self.orig.rename(self.bright / "renamed.parquet")
        info = self.go()
        self.assertTrue(info["pilot_passed"])
        self.assertFalse(info["bulk_started"])
        self.assertEqual(info["bright_epoch_files"], 1)
        self.assertEqual(info["query"]["transit_rows"], 81)
        self.assertEqual(info["query"]["source_id"], str(gate.PREFERRED_ID))
        self.assertEqual(
            info["transfer"]["Mbit_per_s"],
            info["transfer"]["transferred_bytes"] * 4 / 1e6,
        )
        self.assertEqual(len(self.submitted), 1)
        self.assertEqual(len(self.submitted[0][1]), 1)
        self.assertIn("GaiaSource/", self.submitted[0][1][0])
        result = self.go("--start-all")
        self.assertTrue(result["reused_receipt"])
        self.assertEqual(result["stage"], "bulk_complete")
        self.assertEqual(result["bulk_status"]["totals"]["ready"], 2)
        self.assertEqual(len(self.submitted), 2)
        self.assertTrue(all(S in x for x in self.submitted[1][1]))

    def test_complete_preferred_picks_another_tile(self):
        self.copy(self.groups[R][1])
        self.copy(self.groups[S][0])
        self.assertEqual(self.go()["tile"]["region"], S)
        self.assertEqual(len(self.submitted), 1)

    def test_auth_and_path_are_required(self):
        with patch.object(m, "globus", side_effect=RuntimeError("login required")):
            self.assertEqual(self.go("--start-all", rc=1)["failed_at"], "authorization")
        self.mapped = False
        self.go("--start-all", rc=1)
        self.assertEqual(self.submitted, [])

    def test_no_bright_original_or_busy_or_complete(self):
        part = self.bright / (Path(self.groups[R][1].rel).name + ".part")
        part.touch()
        self.go("--start-all", rc=1)
        part.unlink()
        self.copy(self.groups[R][1])
        self.go("--start-all", rc=1)
        self.orig.write_bytes(b"filtered")
        self.go("--start-all", rc=1)
        self.assertFalse(self.submitted)

    def test_zero_bytes_and_threshold(self):
        self.overrides = {"bytes_transferred": 0}
        self.assertEqual(self.go("--start-all", rc=1)["failed_at"], "speed")
        self.overrides = {}
        self.assertEqual(
            self.go("--start-all", "--min-mbps", "100000", rc=1)["failed_at"],
            "speed_threshold",
        )
        self.assertEqual(len(self.submitted), 1)

    def test_corrupt_delivery(self):
        self.damaged = True
        self.assertEqual(self.go("--start-all", rc=1)["failed_at"], "md5")
        self.assertEqual(len(self.submitted), 1)

    def test_wrong_transit_data(self):
        lookup = m.lookup

        def wrong(*args, **kwargs):
            return lookup(*args, **kwargs).slice(1)

        with patch.object(m, "lookup", side_effect=wrong):
            self.assertEqual(
                self.go("--start-all", rc=1)["failed_at"], "index_and_query"
            )
        self.assertEqual(len(self.submitted), 1)

    def test_capacity_gate(self):
        self.free = 20 * 10**12
        report = self.go("--start-all", rc=1)
        self.assertTrue(report["pilot_passed"])
        self.assertFalse(report["bulk_started"])
        self.assertEqual(report["failed_at"], "capacity")
        self.assertEqual(len(self.submitted), 1)

    def test_lost_acknowledgement_and_bulk_restart(self):
        self.lost = True
        self.go("--start-all", rc=1)
        self.lost = False
        self.lost_bulk = True
        self.go("--start-all", rc=1)
        self.assertEqual(self.submitted[0], self.submitted[1])
        self.lost_bulk = False
        self.go(rc=1)
        self.assertEqual(len(self.submitted), 3)
        self.assertEqual(self.go("--start-all")["stage"], "bulk_complete")
        self.assertEqual(self.submitted[2], self.submitted[3])

    def test_failed_task(self):
        self.overrides = {"status": "FAILED"}
        report = self.go("--start-all", rc=1)
        self.assertFalse(report["pilot_passed"])
        self.assertFalse(report["bulk_started"])

    def test_wrong_collection(self):
        self.overrides = {"destination_endpoint_id": str(uuid.uuid4())}
        self.assertEqual(self.go("--start-all", rc=1)["failed_at"], "speed")


if __name__ == "__main__":
    unittest.main(verbosity=2)
