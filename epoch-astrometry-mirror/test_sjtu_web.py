"""Offline regression checks for the HEALPix dashboard and local HTTP service."""

import gzip
import http.client
import json
import math
import re
import sqlite3
import tempfile
import threading
import time
import unittest
from collections import Counter
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import dr4_mirror as mirror
import sjtu_monitor as mon
import sjtu_web as web

R = "801032"


class DashboardTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        for name in ["index", "monitor", ".mirror"]:
            (self.root / name).mkdir()
        self.src = web.Source(self.root, 10)

    def test_manifest_nested_coverage_and_projection(self):
        sky = json.loads((web.HERE / "web/sky.json").read_text())
        self.assertEqual(sky.keys(), web.REGIONS.keys())
        self.assertEqual(sky[R][:3], [8270, 67.5, -69.42255])
        self.assertEqual(sky[R][-1], 19)
        covered = Counter()
        total = 0.0
        for r, (pix, ra, dec, shape, count) in sky.items():
            n = 2 ** (len(r) - 1)
            self.assertEqual(pix, int(r[0], 16) * n * n + int(r[1:], 4))
            self.assertEqual(count, web.REGIONS[r])
            factor = (64 // n) ** 2
            covered.update(range(pix * factor, (pix + 1) * factor))
            area = 0.0
            for part in re.findall("M([^Z]+)Z", shape):
                pts = [tuple(map(float, pair.split(","))) for pair in part.split()]
                area += (
                    abs(
                        sum(
                            x * v - y * u
                            for (x, y), (u, v) in zip(pts, pts[1:] + pts[:1])
                        )
                    )
                    / 2
                )
            self.assertAlmostEqual(
                area * 12 * n * n / (math.pi * 500 * 250), 1, delta=0.015
            )
            total += area
        self.assertEqual(covered, Counter(range(49152)))
        self.assertAlmostEqual(total / (math.pi * 500 * 250), 1, delta=1e-4)

    def test_empty_root_and_no_remote_requests(self):
        with patch.object(mon, "cli", side_effect=AssertionError("remote poll")):
            data = self.src.sample()
        self.assertIsNone(data["eta"])
        self.assertFalse(data["complete"])
        self.assertFalse(data["demo"])
        self.assertEqual(data["series"], [])
        self.assertEqual({v[0] for v in data["tiles"].values()}, {"unknown"})
        self.assertEqual(list((self.root / "monitor").iterdir()), [])
        self.assertNotIn(str(self.root), json.dumps(data))

    def test_batch_verification_and_index_transition(self):
        rows = [mirror.Entry(R, str(i), "0" * 32) for i in range(19)]
        files = {r.rel: (None, "1:2:42:3", "bright") for r in rows[:-1]}
        scan = SimpleNamespace(
            found=files,
            state=lambda e: files[e.rel][2] if e.rel in files else "missing",
        )
        mirror.note_batch(self.root, scan, rows, "transfer")
        self.assertEqual(
            self.src.sample()["tiles"][R], ["transfer", 0, 18, 18, 0, 756, 0]
        )
        mirror.note_batch(self.root, scan, rows, "verify", R)
        self.assertEqual(self.src.sample()["tiles"][R][0], "verify")
        files["18"] = (None, "1:2:123:3", "incoming")
        mirror.note_batch(self.root, scan, rows, "index", R)
        self.assertEqual(
            self.src.sample()["tiles"][R], ["index", 1, 18, 19, 123, 756, 0]
        )
        with closing(sqlite3.connect(self.root / "index" / (R + ".sqlite"))) as db:
            db.execute("CREATE TABLE files(path,sig)")
            db.executemany(
                "INSERT INTO files VALUES (?,?)",
                [
                    (
                        str(
                            self.root
                            / ("raw" if k == "incoming" else "external")
                            / name
                        ),
                        sig,
                    )
                    for name, (_, sig, k) in files.items()
                ],
            )
            db.commit()
        mirror.note_batch(self.root, scan, [], "idle")
        s = self.src.sample()
        self.assertEqual(s["tiles"][R], ["ready", 1, 18, 19, 123, 756, 1])
        self.assertEqual(s["verified"], 19)
        self.assertEqual(s["indexed"], 1)
        self.assertFalse(s["complete"])
        mon.atomic(
            self.root / "sjtu-preflight.json",
            dict(stage="bulk_incomplete", bulk_status={"stale": [[R, "private-path"]]}),
        )
        failed = self.src.sample()
        self.assertEqual(failed["tiles"][R][0], "error")
        self.assertEqual(failed["indexed"], 0)
        self.assertNotIn("private-path", json.dumps(failed))

    def test_older_transfer_and_auth_failure(self):
        pending = self.root / ".mirror/pending.json"
        mon.atomic(pending, {"label": "private"})
        pending.with_suffix(".txt").write_text(
            "table/data/region=801032/a table/data/region=801032/a\n"
        )
        self.assertEqual(self.src.sample()["tiles"][R][0], "transfer")
        mon.atomic(
            self.root / "sjtu-preflight.json", dict(stage="failed", globus_exit_code=4)
        )
        s = self.src.sample()
        self.assertEqual(s["tiles"][R][0], "error")
        self.assertEqual(s["alert"], "AUTH")
        self.assertIsNone(s["eta"])
        self.assertNotIn("private", json.dumps(s))

    def test_new_plan_supersedes_old_batch(self):
        mon.atomic(
            self.root / ".mirror/batch-phase.json",
            dict(phase="index", focus=R, regions={R: {"files": 19}}, at_ns=1),
        )
        (self.root / "plan.csv").write_text(
            "region,action,bytes\n801032,bright,45\n801032,missing,0\n"
        )
        self.assertEqual(self.src.sample()["tiles"][R], ["reused", 0, 1, 1, 0, 45, 0])
        (self.root / "index" / (R + ".building")).touch()
        self.assertEqual(self.src.sample()["tiles"][R][0], "index")

    def test_legacy_monitor_heartbeat_and_stale_eta(self):
        t = int(time.time())
        mon.atomic(
            self.root / "sjtu-preflight.json",
            dict(stage="bulk_sync", started_utc=mon.local_time(t - 600)),
        )
        old = self.src.mon.snapshot(t)
        old["eta_cn"] = mon.local_time(t + 900)
        old["globus"]["transferred_bytes"] = 555
        path = self.root / "monitor/progress.json"
        mon.atomic(path, old)
        s = self.src.sample()
        self.assertEqual(s["eta"], old["eta_cn"])
        self.assertEqual(s["transferred"], 555)
        self.assertFalse(s["stale"])
        old["observed_at"] = mon.local_time(t - 200)
        mon.atomic(path, old)
        stale = self.src.sample()
        self.assertTrue(stale["stale"])
        self.assertIsNone(stale["eta"])
        old["observed_at"] = mon.local_time(t)
        old["run"] = "previous"
        mon.atomic(path, old)
        self.assertTrue(self.src.sample()["stale"])

    def test_throughput_gaps_resets_changes_and_alerts(self):
        rows = [
            (0, "a", 0, None, 0),
            (20, "a", 80_000_000, 3e6, 0),
            (40, "a", 0, 1, 0),
            (60, "b", 3, 1, 0),
            (300, "b", 4, 1, 0),
            (320, "b", 5, 1, 1),
            (340, "b", 6, 1, 0),
            (360, "b", 6, 0, 0),
        ]
        series = web.history(rows)
        self.assertEqual(series[1], [20, 4, 3])
        self.assertEqual(
            [s[1] for s in series], [None, 4, None, None, None, None, None, 0]
        )
        self.assertIsNone(series[5][2])

    def test_history_persists_and_expires(self):
        t = int(time.time())
        folder = self.root / "monitor"
        for when, n in [
            (t - 8 * 86400, 100),
            (t - 30, 0),
            (t, 30_000_000),
            (t, 60_000_000),
        ]:
            mon.record_sample(
                folder,
                dict(
                    observed_at=mon.local_time(when),
                    run="r",
                    globus=dict(transferred_bytes=n, avg_Bps=1e6),
                    alert=None,
                ),
            )
        self.assertEqual(
            web.Source(self.root, 10).sample()["series"], [[t - 30, None, 1], [t, 2, 1]]
        )
        with closing(sqlite3.connect(folder / "speed.sqlite")) as db:
            self.assertEqual(
                db.execute("select count(*) from samples").fetchone()[0], 2
            )
        with patch.object(web, "read_history", side_effect=sqlite3.OperationalError()):
            self.assertEqual(self.src.sample()["series"], [])

    def test_private_viewer_key(self):
        p = self.root / "secret" / "view.key"
        key = web.get_key(p)
        self.assertEqual(p.stat().st_mode & 0o777, 0o600)
        self.assertEqual(key, web.get_key(p))
        link = self.root / "link"
        link.symlink_to(p)
        with self.assertRaises(PermissionError):
            web.get_key(link)
        p.chmod(0o640)
        with self.assertRaises(PermissionError):
            web.get_key(p)

    def test_demo_is_separate(self):
        with (
            patch.object(web, "Source", side_effect=AssertionError),
            patch.object(mon, "cli", side_effect=AssertionError),
        ):
            data = web.Demo(10).sample()
        self.assertTrue(data["demo"])
        self.assertEqual(len(data["tiles"]), 1788)
        self.assertEqual(data["verified"], sum(r[3] for r in data["tiles"].values()))
        self.assertTrue(
            all(
                0 <= a + b == c <= web.REGIONS[r]
                for r, (_, a, b, c, *_) in data["tiles"].items()
            )
        )

    def test_loopback_auth_read_only_and_static_allowlist(self):
        feed = web.Feed(self.src)
        key = web.get_key(self.root / "secret.key")
        auth = {"Authorization": "Bearer " + key}
        with web.make_server(0, feed, key) as server:
            self.assertEqual(server.server_address[0], "127.0.0.1")
            thread = threading.Thread(
                target=server.serve_forever, args=(0.05,), daemon=True
            )
            thread.start()

            def request(path="/api/status", headers=None, method="GET"):
                with closing(
                    http.client.HTTPConnection(*server.server_address, timeout=5)
                ) as conn:
                    conn.request(method, path, headers=headers or {})
                    reply = conn.getresponse()
                    return reply.status, reply.read(), reply.headers

            try:
                self.assertEqual(request()[0], 401)
                self.assertEqual(
                    request(headers={"Authorization": "Bearer wrong"})[0], 401
                )
                self.assertEqual(request(headers=auth)[0], 503)
                feed.refresh()
                self.assertEqual(
                    request(headers={**auth, "Host": "example.org"})[0], 403
                )
                self.assertEqual(
                    request(headers={**auth, "Origin": "https://example.org"})[0], 403
                )
                self.assertEqual(request(headers=auth, method="POST")[0], 501)
                for path in [
                    "/.mirror/pending.json",
                    "/../secret.key",
                    "/index",
                    "/api/status?key=test",
                ]:
                    self.assertEqual(request(path, auth)[0], 404)
                for path in web.ASSETS:
                    status, body, headers = request(path)
                    self.assertEqual(status, 200)
                    self.assertNotIn(key.encode(), body)
                    self.assertEqual(headers["Cache-Control"], "no-store")
                status, body, headers = request(
                    headers={**auth, "Accept-Encoding": "gzip"}
                )
                self.assertEqual(status, 200)
                self.assertEqual(headers["Content-Encoding"], "gzip")
                self.assertEqual(len(json.loads(gzip.decompress(body))["tiles"]), 1788)
            finally:
                server.shutdown()
                thread.join(3)


if __name__ == "__main__":
    unittest.main()
