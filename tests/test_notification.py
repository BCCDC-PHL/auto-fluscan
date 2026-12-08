import json
import os

import pytest

pytest.importorskip("requests")
pytest.importorskip("jinja2")

from auto_fluscan import analysis, core, notification, parsers

from test_auto_fluscan import RUN_ID, _config, _summary_folder


class FakeResponse:
    def __init__(self, status_code, body=None):
        self.status_code = status_code
        self.ok = status_code < 400
        self._body = body or {}
        self.text = json.dumps(self._body)

    def json(self):
        return self._body


def _notifying_run(tmp_path, monkeypatch, auth_status):
    """Run analyze_run with emails on, fluscan-nf faked, and the notification API's POSTs recorded."""
    config = _config(tmp_path)
    config["notification"] = {
        "send_notification_emails": True, "recipient_email_addresses": ["someone@example.org"],
        "auth_url": "https://auth", "email_url": "https://email", "client_id": "id",
        "client_secret": "secret", "sender_email": "noreply@example.org",
    }
    _summary_folder(tmp_path)
    run = next(core.find_runs(config))

    def fake_pipeline(config, pipeline, run, dry_run=False):
        os.makedirs(os.path.join(run["output_dir"], "aggregate"))
        parsers.write_csv([{"input_id": "S1", "sample_id": "S1", "db": "chicken2021"}],
                          os.path.join(run["output_dir"], "aggregate", "sample_ids.csv"))
        # PA is absent, so it shows as MISSING.
        parsers.write_csv([{"sample_id": "S1", "segment": segment, "status": status, "reasons": reasons, "coverage_pct": "100.000"}
                           for segment, status, reasons in (
                               ("PB2", "PASS", ""), ("PB1", "FAIL", "stop_codons"), ("HA", "WARN", "coverage"),
                               ("NP", "PASS", ""), ("NA", "PASS", ""), ("M", "PASS", ""), ("NS", "PASS", ""))],
                          os.path.join(run["output_dir"], "aggregate", "nextclade_qc_summary.tsv"), delimiter="\t")
        return True
    monkeypatch.setattr(analysis, "run_pipeline", fake_pipeline)

    posts = []

    def fake_post(url, **kwargs):
        posts.append((url, kwargs))
        if url == "https://auth":
            return FakeResponse(auth_status, {"access_token": "token"})
        return FakeResponse(201)
    monkeypatch.setattr(notification.requests, "post", fake_post)

    assert core.analyze_run(config, run)
    html_path = os.path.join(config["analysis_output_dir"], RUN_ID, f"{RUN_ID}_notification_email.html")
    return posts, html_path


def test_run_complete_email_is_sent(tmp_path, monkeypatch, caplog):
    caplog.set_level("INFO")
    posts, html_path = _notifying_run(tmp_path, monkeypatch, auth_status=200)

    assert [url for url, _ in posts] == ["https://auth", "https://email"]
    email_request = posts[1][1]
    assert email_request["headers"]["Authorization"] == "Bearer token"
    email = email_request["json"]["email"]
    assert email["to"] == ["someone@example.org"]
    assert email["subject"] == f"[auto-fluscan] Analysis Complete: {RUN_ID} (test)"
    for text in ("S1", "25-7015--WLH25-1607", "S3", "S4", "skipped_no_fasta", "Segment QC",
                 '"seg-fail">FAIL', '"seg-warn">WARN', '"seg-missing">MISSING', '"seg-na">N/A'):
        assert text in email["body"]
    with open(html_path) as f:
        assert f.read() == email["body"] + "\n"
    assert "email_notification_sent" in caplog.text


def test_failed_authentication_skips_send_but_keeps_html(tmp_path, monkeypatch, caplog):
    posts, html_path = _notifying_run(tmp_path, monkeypatch, auth_status=401)

    assert [url for url, _ in posts] == ["https://auth"]
    assert os.path.exists(html_path)
    assert "email_authentication_failed" in caplog.text
    assert "email_notification_sent" not in caplog.text
