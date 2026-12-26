"""Exercise the network adapter using local responses. No HTTP calls."""
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import replay

try:
    import gaia_dr4_gw_grbsn_search as live
except ModuleNotFoundError as exc:
    if exc.name not in {"pandas", "numpy", "requests"}:
        raise
    live = None


@unittest.skipIf(live is None, "Install requirements.txt to test archive access")
class TestRefresh(unittest.TestCase):
    def test_identifiers_and_empty_vs_failed(self):
        sid = "3565784211097202688"
        head = "source_id,transit_id,g_obs_time,g_flux,g_flux_error\n"
        self.assertTrue(live.read_archive_csv(head, sid).empty)
        line = f"{sid},84356792957157455,2922.39504,628,9\n"
        ep = live.read_archive_csv(head + line, sid)
        self.assertEqual(ep.transit_id.iloc[0], "84356792957157455")
        with self.assertRaises(ValueError):
            live.read_archive_csv(head + line, "100")
        with self.assertRaises(ValueError):
            live.read_archive_csv(head + line + line, sid)
        with patch.object(live.requests, "get") as get, patch.object(live.time, "sleep"):
            get.return_value.status_code = 200
            get.return_value.text = "<html>Try again later</html>"
            with self.assertRaises(RuntimeError):
                live.fetch_epoch_photometry(int(sid), retries=1)
            get.return_value.status_code = 204
            self.assertTrue(live.fetch_epoch_photometry(int(sid), retries=1).empty)

    def test_xp_requires_data(self):
        with patch.object(live.requests, "get") as get, patch.object(live.time, "sleep"):
            response = get.return_value.__enter__.return_value
            response.status_code = 200
            response.iter_lines.return_value = [b"source_id,flux"]
            self.assertFalse(live.check_epoch_xp(101, retries=1))
            response.iter_lines.return_value = [b"source_id,flux", b"101,321"]
            self.assertTrue(live.check_epoch_xp(101, retries=1))
            response.iter_lines.return_value = [b"not_a_csv"]
            self.assertIsNone(live.check_epoch_xp(101, retries=1))

    def test_nearest_source_is_one_row(self):
        candidates = live.read_archive_csv(
            "target_id,source_id,sep_arcsec,ruwe\nx,201,1.2,1.0\nx,202,0.2,\n")
        nearest = live.nearest_sources(candidates).iloc[0]
        self.assertEqual(nearest["source_id"], "202")
        self.assertTrue(live.pd.isna(nearest["ruwe"]))

    def test_full_refresh_from_archived_fluxes(self):
        # Reconstruct a mock DataLink response. The real archive was not contacted.
        catalog, summary, phot, pairs = replay.load(replay.DATA)
        cones = iter(catalog)
        ids = {row["gaia_source_id"]: key for key, row in summary.items() if row["gaia_source_id"]}

        def tap(query):
            if "all_source_astrometry" not in query:
                return live.read_archive_csv("source_id,name\n")
            key = next(cones)
            t = catalog[key]
            sid = summary[key]["gaia_source_id"]
            head = "source_id,ra,dec,raw_g_mean_mag,in_gaia_source,ruwe\n"
            return live.read_archive_csv(head + (f"{sid},{t['ra_deg']},{t['dec_deg']},18,True,\n" if sid else ""))

        def epochs(sid):
            df = live.pd.DataFrame(phot[ids[str(sid)]])
            df["g_obs_time"] = df.mjd.astype(float) - 55197
            return df

        with tempfile.TemporaryDirectory() as base, patch.object(live, "tap_query_csv", tap), \
                patch.object(live, "fetch_epoch_photometry", epochs), \
                patch.object(live, "check_epoch_xp", return_value=None), \
                patch.object(live.time, "sleep"), contextlib.redirect_stdout(io.StringIO()):
            output = Path(base) / "sample"
            live.refresh(output)
            with self.assertRaises(FileExistsError):
                live.refresh(output)
            fresh = replay.build(output)
            for name, rows in replay.build().items():
                if name not in {"targets", "position_checks"}:  # synthetic cone positions have zero separation
                    self.assertEqual(replay.encode(fresh[name]), replay.encode(rows), name)
            for r in fresh["position_checks"]:
                self.assertAlmostEqual(r["gaia_direct_arcsec"], r["center_offset_arcsec"], places=5)
            new = replay.index(replay.read(output / replay.SUMMARY))
            self.assertEqual(new["GRB171205A_SN2017iuk"]["peak_snr_vs_base"], "")
            self.assertEqual(new["J120437.98+500024.0"]["p_emp_vs_baseline"], "")
            self.assertEqual(new["J124942.30+344928.9"]["flare_pm45_peak_snr"], "2.98")
