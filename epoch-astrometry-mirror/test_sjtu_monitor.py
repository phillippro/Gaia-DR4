"""Monitor tests never send mail or contact Globus."""

import contextlib
import io
import json
import os
import sqlite3
import tempfile
import time
import unittest
import uuid
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import dr4_mirror as mirror
import sjtu_monitor as mon
import sjtu_preflight as gate


class MonitorTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.m = self.root / ".mirror"
        self.m.mkdir()
        (self.root / "index").mkdir()
        self.monitor = mon.Monitor(self.root, live=False)
        self.start = int(time.time()) + 1
        self.now = self.start + 100
        self.tid = str(uuid.uuid4())
        self.report = dict(
            stage="bulk_sync",
            started_utc=mon.local_time(self.start - 60),
            bulk_started_utc=mon.local_time(self.start),
        )
        self.save()
        self.job = dict(
            task_id=self.tid,
            status="SUCCEEDED",
            bytes_transferred=100_000_000,
            request_time=mon.local_time(self.start),
            completion_time=mon.local_time(self.start + 10),
            finished_utc=mon.local_time(self.start + 10),
        )
        self.write(self.tid + ".json", self.job)
        self.write("pilot-transfer.json", self.job)
        path = self.root / "plan.csv"
        path.write_text(
            "region,action,bytes\n000,raw,50000000\n000,bright,100000000\n001,missing,0\n"
        )
        for ctx in [
            patch.object(mon, "SKY_BYTES", 1_000_000_000),
            patch.object(mon, "FILES", 3),
            patch.object(mon, "REGIONS", 2),
            patch.dict(os.environ, {"DR4_ALERT_TO": ""}),
            contextlib.redirect_stderr(io.StringIO()),
        ]:
            if hasattr(ctx, "start"):
                ctx.start()
                self.addCleanup(ctx.stop)
            else:
                ctx.__enter__()
                self.addCleanup(ctx.__exit__, None, None, None)

    def save(self):
        mon.atomic(self.root / "sjtu-preflight.json", self.report)

    def write(self, name, obj):
        mon.atomic(self.m / name, obj)

    def index(self, region, files):
        path = self.root / "index" / (region + ".sqlite")
        with contextlib.closing(sqlite3.connect(path)) as db:
            db.execute("CREATE TABLE files(path TEXT,sig TEXT)")
            db.executemany(
                "INSERT INTO files VALUES(?,?)",
                [(str(self.root / k / f"data{x}"), f"1:2:{x}:0:0") for k, x in files],
            )
            db.commit()
        os.utime(path, (self.now, self.now))

    def snap(self):
        return self.monitor.snapshot(self.now)

    def test_overlap_dedup_and_shanghai_eta(self):
        self.index("000", [("raw", 50_000_000), ("external", 100_000_000)])
        s = self.snap()
        self.assertEqual(s["inventory"]["verified_bytes"], 150_000_000)
        self.assertEqual(s["inventory"]["reused_bytes"], 100_000_000)
        self.assertEqual(s["globus"]["task_count"], 1)
        self.assertEqual(s["globus"]["avg_Bps"], 10_000_000)
        self.assertEqual(s["eta_cn"], mon.local_time(self.now + 85))
        self.assertTrue(s["eta_cn"].endswith("+08:00"))

    def test_pending_and_archived_task_are_counted_once(self):
        self.write("pending.json", dict(self.job, status="ACTIVE"))
        self.assertEqual(self.snap()["globus"]["transferred_bytes"], 100_000_000)
        pending = dict(
            task_id=str(uuid.uuid4()),
            request_time=mon.local_time(self.now - 30),
            observed_utc=mon.local_time(self.now),
            status="ACTIVE",
            bytes_transferred=60_000_000,
        )
        self.write("pending.json", pending)
        s = self.snap()
        self.assertEqual(s["globus"]["active_bytes"], 60_000_000)
        self.assertEqual(s["globus"]["avg_Bps"], 4_000_000)
        self.assertEqual(s["inventory"]["verified_bytes"], 150_000_000)

    def test_index_appears_then_complete(self):
        self.assertEqual(self.snap()["inventory"]["verified_files"], 2)
        self.index("000", [("raw", 50_000_000), ("external", 100_000_000)])
        self.index("001", [("raw", 850_000_000)])
        s = self.snap()
        self.assertEqual(s["effective_Bps"], 8_500_000)
        self.assertEqual(s["remaining_estimate_bytes"], 0)
        self.assertFalse(s["complete"])
        self.report["stage"] = "bulk_complete"
        self.save()
        self.assertTrue(self.snap()["complete"])

    def test_rate_after_index_and_suppression(self):
        with patch.object(mon, "FILES", 4):
            (self.root / "plan.csv").write_text(
                "region,action,bytes\n000,raw,50000000\n000,bright,100000000\n001,missing,0\n002,missing,0\n"
            )
            self.index("001", [("raw", 200_000_000)])
            s = self.snap()
            self.assertEqual(s["eta_basis"], "verified")
            self.assertEqual(s["remaining_seconds"], 325)
            self.report.update(stage="failed", failed_at="capacity")
            self.save()
            self.assertIsNone(self.snap()["eta_cn"])
            self.assertEqual(self.snap()["alert"], "DISK")

    def test_no_plan_or_no_timed_samples(self):
        (self.m / (self.tid + ".json")).unlink()
        self.assertIsNone(self.snap()["globus"]["avg_Bps"])
        self.assertIsNone(self.snap()["eta_cn"])
        (self.root / "plan.csv").unlink()
        self.assertIsNone(self.snap()["remaining_estimate_bytes"])

    def test_active_auth_and_inactive(self):
        pending = dict(
            status="ACTIVE", task_id=str(uuid.uuid4()), nice_status="Creds Expired"
        )
        for fields, issue in [
            ({}, "AUTH"),
            ({"nice_status": "OK", "nice_status_expires_in": "0"}, "AUTH"),
            ({"nice_status": "PERMISSION_DENIED"}, "ACCESS"),
            ({"nice_status": None, "status": "INACTIVE"}, "INACTIVE"),
            ({"nice_status": "Queued", "nice_status_expires_in": "-1"}, None),
        ]:
            self.write("pending.json", {**pending, **fields})
            self.assertEqual(self.snap()["alert"], issue)

    def test_terminal_failure_survives_restart_until_new_run(self):
        self.write(self.tid + ".json", dict(self.job, status="FAILED"))
        self.assertEqual(self.snap()["alert"], "TRANSFER")
        self.report.update(started_utc=mon.local_time(self.now))
        self.save()
        self.assertIsNone(self.snap()["alert"])

    def test_legacy_remote_poll_is_read_only(self):
        tid = str(uuid.uuid4())
        self.write("pending.json", {"task_id": tid})
        before = (self.m / "pending.json").read_bytes()
        with patch.object(
            mon, "cli", return_value=({"task_id": tid, "status": "FAILED"}, None)
        ) as cli:
            self.assertEqual(
                mon.Monitor(self.root).snapshot(self.now)["alert"], "TRANSFER"
            )
            cli.assert_called_once_with("task", "show", tid)
        self.assertEqual(before, (self.m / "pending.json").read_bytes())

    def test_expired_login_and_no_leak(self):
        with patch.object(
            mon.subprocess,
            "run",
            return_value=SimpleNamespace(returncode=4, stderr="private"),
        ):
            s = mon.Monitor(self.root).snapshot(self.now)
            self.assertEqual(s["alert"], "AUTH")
            self.assertNotIn("private", json.dumps(s))

    def test_dedup_then_recovery(self):
        s = self.snap()
        with (
            patch.dict(os.environ, {"DR4_ALERT_TO": "test@example.invalid"}),
            patch.object(mon, "send_mail") as mail,
        ):
            for fault in ["AUTH", "AUTH", None, "AUTH"]:
                mon.publish(self.root, dict(s, alert=fault))
            self.assertEqual(mail.call_count, 2)
            self.assertEqual(
                len((self.root / "monitor" / "alerts.jsonl").read_text().splitlines()),
                2,
            )
            self.assertEqual(
                mon.read(self.root / "monitor" / "progress.json")["alert"], "AUTH"
            )

    def test_mail_outage_and_retry_do_not_abort(self):
        s = dict(self.snap(), alert="TRANSFER")
        with (
            patch.dict(os.environ, {"DR4_ALERT_TO": "test@example.invalid"}),
            patch.object(mon, "send_mail", side_effect=OSError("private")) as mail,
        ):
            mon.publish(self.root, s)
            mon.publish(self.root, s)
            self.assertEqual(mail.call_count, 1)
            with patch.object(mon.time, "time", return_value=time.time() + 301):
                mon.publish(self.root, s)
            self.assertEqual(mail.call_count, 2)
            self.assertNotIn(
                "private", (self.root / "monitor" / "alerts.jsonl").read_text()
            )

    def test_fast_failure_under_launcher(self):
        bright = self.root.parent / (self.root.name + "_bright")
        bright.mkdir()
        self.addCleanup(bright.rmdir)
        with patch.object(
            mirror, "globus", side_effect=mirror.GlobusError(4, "secret-token")
        ):
            rc = gate.main(
                [
                    "--watch",
                    "--root",
                    str(self.root),
                    "--dest-id",
                    str(uuid.uuid4()),
                    "--dest-path",
                    "/incoming",
                    "--bright",
                    str(bright),
                    "--start-all",
                ]
            )
        self.assertEqual(rc, 1)
        report = mon.read(self.root / "monitor" / "progress.json")
        self.assertEqual(report["alert"], "AUTH")
        self.assertNotIn("secret-token", json.dumps(report))
        self.assertFalse(mon.read(self.root / "sjtu-preflight.json")["bulk_started"])

    def test_snapshot_has_no_side_effects(self):
        with (
            patch.object(mon, "send_mail") as send,
            contextlib.redirect_stdout(io.StringIO()) as buf,
        ):
            self.assertEqual(
                mon.main(["--root", str(self.root), "--local", "--json"]), 0
            )
            self.assertEqual(
                json.loads(buf.getvalue())["inventory"]["reused_bytes"], 100_000_000
            )
        send.assert_not_called()
        self.assertFalse((self.root / "monitor").exists())

    def test_smtp_ssl_and_secret_file_permissions(self):
        file = self.root / "smtp.pass"
        file.write_text("fake-password\n")
        cfg = {
            "DR4_SMTP_HOST": "smtp.example.invalid",
            "DR4_SMTP_USER": "test@example.invalid",
            "DR4_SMTP_PASSWORD_FILE": str(file),
            "DR4_SMTP_PORT": "465",
        }
        with (
            patch.dict(os.environ, cfg),
            patch.object(mon.smtplib, "SMTP_SSL") as client,
        ):
            file.chmod(0o644)
            with self.assertRaises(PermissionError):
                mon.send_mail("test@example.invalid", "unit", "body")
            client.assert_not_called()
            file.chmod(0o600)
            mon.send_mail("test@example.invalid", "unit", "body")
            smtp = client.return_value.__enter__.return_value
            smtp.login.assert_called_once_with("test@example.invalid", "fake-password")
            smtp.send_message.assert_called_once()
            self.assertNotIn(
                "fake-password", smtp.send_message.call_args.args[0].as_string()
            )

    def test_poll_records_expiry_without_event_text(self):
        p = self.m / "pending.json"
        tid = str(uuid.uuid4())
        self.write(p.name, {"task_id": tid})
        current = dict(
            task_id=tid,
            status="INACTIVE",
            nice_status="Creds Expired",
            nice_status_expires_in="0",
            bytes_transferred=232,
            details="PRIVATE",
        )
        with patch.object(mirror, "gjson", return_value=current):
            with self.assertRaises(RuntimeError):
                mirror.wait_job(self.root, p, 5)
        self.assertNotIn("PRIVATE", p.read_text())
        self.assertEqual(self.snap()["alert"], "AUTH")
        self.assertEqual(self.snap()["globus"]["active_bytes"], 232)

    def test_new_submission_requests_native_failure_mail(self):
        tid = str(uuid.uuid4())
        entry = mirror.Entry("001", "data/one.parquet", "a" * 32)
        status = {**self.job, "task_id": tid}
        with (
            patch.object(mirror, "globus", return_value="example"),
            patch.object(
                mirror, "gjson", side_effect=[{"task_id": tid}, status]
            ) as command,
        ):
            mirror.submit(self.root, [entry], "/", "test:/", 15)
        args = command.call_args_list[0].args
        self.assertEqual(args[args.index("--notify") + 1], "failed,inactive")
        self.assertEqual(
            mon.read(self.m / (tid + ".json"))["completion_time"],
            status["completion_time"],
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
