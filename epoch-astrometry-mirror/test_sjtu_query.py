"""Local regression tests using the distributed DR4 extracts. No Globus required."""

import csv
import gzip
import http.client
import io
import json
import math
import tempfile
import threading
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch
from urllib.parse import urlencode

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import dr4_mirror as m
import sjtu_query as q
import sjtu_web as w

SID = "4655596290893910272"
R = "801032"
A = 69.26450874013862
D = -70.86756366604051
POS = {"ra": str(A), "dec": str(D), "radius": "5"}
SAMPLE = Path(__file__).resolve().parent / "pilot_801032"


class QueryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.root = Path(tmp.name).resolve()
        table = pq.read_table(SAMPLE / "sample_epoch_astrometry.parquet")
        found = {}
        entries = []
        # Repartition the small bundled sample to exercise the real readiness gate.
        for k in range(19):
            source = k == 18
            path = cls.root / "raw" / (str(k) + ".parquet")
            path.parent.mkdir(exist_ok=True)
            rel = m.TABLES[int(source)] + "/data/region=" + R + "/" + path.name
            size = table.num_rows // 18
            part = (
                pq.read_table(SAMPLE / "sample_gaia_source.parquet")
                if source
                else table.slice(k * size, size if k < 17 else None)
            )
            pq.write_table(part, path, row_group_size=32, write_statistics=k != 0)
            found[rel] = (path, m.stamp(path), "raw")
            entries.append(m.Entry(R, rel, m.digest(path)))
        m.build(cls.root, R, entries, found)
        cls.archive = q.Archive(cls.root)
        cls.feed = w.Feed(w.Source(cls.root, 10))
        cls.feed.refresh()
        cls.ready = cls.feed.ready
        cls.viewer = w.get_key(cls.root / "v.key")
        cls.student = w.get_key(cls.root / "q.key")
        cls.server = w.make_server(0, cls.feed, cls.viewer, cls.student)
        cls.addClassCleanup(cls.server.server_close)
        thread = threading.Thread(
            target=cls.server.serve_forever, args=(0.05,), daemon=True
        )
        thread.start()
        cls.addClassCleanup(cls.server.shutdown)

    def request(self, url, token=None, **extra):
        h = {"Authorization": "Bearer " + token} if token else {}
        with closing(
            http.client.HTTPConnection(*self.server.server_address, timeout=45)
        ) as conn:
            conn.request("GET", url, headers={**h, **extra})
            r = conn.getresponse()
            data = r.read()
            if r.headers.get("Content-Encoding") == "gzip":
                data = gzip.decompress(data)
            return r.status, data, r.headers

    def test_visibility_and_query_scope(self):
        self.assertEqual(self.ready, {R})
        for route in ["/api/epochs?source_id=" + SID, "/api/cone?" + urlencode(POS)]:
            self.assertEqual(self.request(route)[0], 401)
            self.assertEqual(self.request(route, self.viewer)[0], 403)
            self.assertEqual(
                self.request(route, self.student, Origin="https://example.org")[0], 403
            )
            self.assertEqual(self.request(route, self.student)[0], 200)
        self.assertIsNone(
            self.request("/api/status", self.viewer)[2].get("X-DR4-Query")
        )
        self.assertEqual(
            self.request("/api/status", self.student)[2]["X-DR4-Query"], "1"
        )
        with self.assertRaises(ValueError):
            w.make_server(0, self.feed, self.viewer, self.viewer)
        with self.assertRaises(ValueError):
            w.make_server(0, w.Feed(w.Demo(10)), None, self.student)

    def test_metadata_and_exact_ccd_values(self):
        code, raw, h = self.request(
            "/api/epochs?source_id=" + SID, self.student, **{"Accept-Encoding": "gzip"}
        )
        self.assertEqual(code, 200)
        self.assertEqual(h["Cache-Control"], "no-store")
        self.assertNotIn(str(self.root).encode(), raw)
        self.assertNotIn(b"NaN", raw)
        data = json.loads(raw)
        self.assertEqual(data["source_id"], SID)
        self.assertEqual(data["transits"], 81)
        self.assertEqual(data["columns"], 37)
        self.assertEqual(data["slots"], 810)
        pts = data["points"]
        self.assertEqual(len(pts), 679)
        self.assertEqual(sum(p[3] is True for p in pts), 606)
        self.assertTrue(
            all(isinstance(p[4], str) and isinstance(p[8], str) for p in pts)
        )
        self.assertTrue(all(p[0] == int(p[8]) / q.DAY_NS for p in pts))
        self.assertEqual(pts, sorted(pts, key=lambda p: p[0]))

    def test_parquet_and_csv_round_trip(self):
        url = "/api/epochs?source_id=" + SID + "&format="
        code, raw, h = self.request(url + "parquet", self.student)
        self.assertEqual(code, 200)
        self.assertIn(SID + ".parquet", h["Content-Disposition"])
        t = pq.read_table(pa.BufferReader(raw))
        ref = m.lookup(self.root, SID)
        self.assertEqual(t.shape, ref.shape)
        self.assertEqual(t.schema.names, ref.schema.names)
        self.assertEqual(t["source_id"].to_pylist(), [int(SID)] * 81)
        self.assertEqual(t["obs_time_tcb"].to_pylist(), ref["obs_time_tcb"].to_pylist())
        np.testing.assert_allclose(
            t["centroid_pos_al"].to_pylist(),
            ref["centroid_pos_al"].to_pylist(),
            equal_nan=True,
        )
        code, raw, h = self.request(url + "csv", self.student)
        self.assertEqual(code, 200)
        rows = list(csv.DictReader(io.StringIO(raw.decode())))
        self.assertEqual(len(rows), 810)
        self.assertEqual(sum(bool(x["centroid_pos_al_mas"]) for x in rows), 679)
        self.assertEqual(
            int(rows[0]["obs_time_tcb_ns"]), ref["obs_time_tcb"][0].as_py()[0]
        )
        self.assertEqual(rows[0]["source_id"], SID)
        self.assertEqual(int(rows[0]["transit_id"]), ref["transit_id"][0].as_py())

    def test_cone_uses_epoch_positions_and_deduplicates(self):
        data = self.archive.cone(POS, self.ready)
        self.assertEqual(data["scanned"], [R])
        self.assertTrue(data["missing"])
        self.assertFalse(data["failed"])
        self.assertEqual(data["count"], 1)
        hit = data["hits"][0]
        self.assertEqual(hit["source_id"], SID)
        self.assertEqual(hit["transits"], 81)
        self.assertLess(hit["sep"], 1e-6)
        self.assertAlmostEqual(hit["g"], 16.115198, places=5)
        no_data = self.archive.cone(POS, set())
        self.assertFalse(no_data["hits"])
        self.assertIn(R, no_data["missing"])

    def test_angles_and_polar_wrap(self):
        self.assertAlmostEqual(q.angle("04:37:03.4820976", True), A, places=6)
        self.assertAlmostEqual(q.angle("-70 52 03.2292"), D, places=6)
        self.assertAlmostEqual(q.angle("-00:15:00"), -0.25)
        self.assertAlmostEqual(q.separation(359.9999, 0.0, 0.0, 0.0), 0.36, places=6)
        self.assertAlmostEqual(
            q.separation(180.0, 89.9999, 0.0, 89.9999), 0.72, places=6
        )
        self.assertIn(R, self.archive.nearby(A, D, 5))
        self.assertGreater(len(self.archive.nearby(0, 90, 20)), 1)
        for s in ("1:60:00", "-92", "nan", "1::", "00:00:60"):
            with self.assertRaises(q.Problem):
                q.angle(s)

    def test_cone_wrap_without_footer_statistics(self):
        for statistics in (True, False):
            p = self.root / ("test" + str(statistics) + ".parquet")
            pq.write_table(
                pa.table(
                    dict(
                        source_id=[1, 2, 3, 4],
                        ra0=[359.9999, 0.0002, 180.0, 20.0],
                        dec0=[0.0, 0.0, 89.9999, 0.0],
                    )
                ),
                p,
                write_statistics=statistics,
                row_group_size=1,
            )
            found = {}
            q.candidates(str(p), m.stamp(p), 0.0, 0.0, 1, found)
            self.assertEqual(set(found), {1, 2})
            found = {}
            q.candidates(str(p), m.stamp(p), 0.0, 89.9999, 1, found)
            self.assertEqual(set(found), {3})

    def test_no_positions_and_empty_vectors(self):
        t = pa.Table.from_pylist(
            [
                dict(
                    source_id=1,
                    transit_id=2,
                    ra0=None,
                    dec0=None,
                    obs_time_tcb=[1, 2, 3],
                    centroid_pos_al=[math.nan, None, math.inf],
                    used_by_agis_al=[True],
                )
            ]
        )
        data = q.result_for(t, "1", "000", None, "json")
        self.assertFalse(data["points"])
        self.assertEqual(data["slots"], 3)
        self.assertIsNone(data["g"])
        json.dumps(data, allow_nan=False)

    def test_refuse_invalid_ids_and_parameters(self):
        for value in [
            "0",
            "-5",
            "6.1234e18",
            "nan",
            str(2**63),
            "../file",
            SID + "&source_id=" + SID,
            SID + "&format=xlsx",
            SID + "&path=raw",
        ]:
            self.assertEqual(
                self.request("/api/epochs?source_id=" + value, self.student)[0], 400
            )
        for qs in [
            "ra=360&dec=0&radius=5",
            "ra=1&dec=91&radius=2",
            "ra=NaN&dec=0&radius=10",
            "ra=1&dec=2&radius=0",
            "ra=1&dec=2&radius=61",
            "ra=1&dec=2",
            "ra=1&dec=2&radius=5&file=raw",
        ]:
            self.assertEqual(self.request("/api/cone?" + qs, self.student)[0], 400)

    def test_analysis_api(self):
        url = "/api/analyze?source_id=" + SID
        self.assertEqual(self.request(url)[0], 401)
        self.assertEqual(self.request(url, self.viewer)[0], 403)
        self.assertEqual(self.request(url + "&threshold=nan", self.student)[0], 422)
        self.assertEqual(self.request(url + "&predict=x", self.student)[0], 400)
        self.assertEqual(self.request(url + "&path=raw", self.student)[0], 400)
        with self.archive.fitting, self.assertRaises(q.Problem) as exc:
            self.archive.request("/api/analyze", "source_id=" + SID, self.ready)
        self.assertEqual(exc.exception.code, 429)
        status, body, _ = self.request(url + "&predict=1", self.student)
        self.assertEqual(status, 200)
        d = json.loads(body)
        self.assertEqual(d["source_id"], SID)
        self.assertEqual(d["n"], 69)
        self.assertEqual(d["catalogs"]["status"], "covered")
        self.assertIsNone(d["catalogs"]["oo"])
        self.assertEqual(d["holdout"]["n_train"], 51)
        self.assertNotIn(str(self.root).encode(), body)

    def test_unpublished_stale_and_concurrency(self):
        url = "/api/epochs?source_id="
        self.assertEqual(self.request(url + str(int(SID) + 1), self.student)[0], 404)
        self.assertEqual(self.request(url + "1", self.student)[0], 404)
        with self.assertRaises(q.Problem) as ctx:
            self.archive.epochs({"source_id": SID}, set())
        self.assertEqual(ctx.exception.code, 409)
        with patch.object(m, "stamp", return_value="changed"):
            code, body, _ = self.request(url + SID, self.student)
            self.assertEqual(code, 409)
            self.assertNotIn(str(self.root).encode(), body)
            self.assertEqual(self.archive.cone(POS, self.ready)["failed"], [R])
        with (
            self.archive.slots,
            self.archive.slots,
            self.assertRaises(q.Problem) as ctx,
        ):
            self.archive.request("/api/cone", urlencode(POS), self.ready)
        self.assertEqual(ctx.exception.code, 429)


if __name__ == "__main__":
    unittest.main()
