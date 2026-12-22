"""B-12: GEO fetch retries, atomicity, integrity, attribution, pairing aliases."""
import gzip
import json
import sys

import pandas as pd
import pytest
import requests

from conftest import load_script

m00 = load_script("00_fetch_geo.py")
utils = load_script("stage1_utils.py")


class FakeResp:
    def __init__(self, status=200, body=b"", headers=None):
        self.status_code = status
        self._body = body
        self.headers = headers or {}
        self.text = body.decode("utf-8", "replace")

    def iter_content(self, chunk_size=8192):
        for i in range(0, len(self._body), chunk_size):
            yield self._body[i:i + chunk_size]

    def close(self):
        pass


def gz_bytes(text):
    import io
    buf = io.BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb") as f:
        f.write(text.encode())
    return buf.getvalue()


MATRIX = (
    '!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"\n'
    '!Sample_organism_ch1\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\n'
    '!Sample_source_name_ch1\t"tumor"\t"tumor"\t"normal"\t"normal"\n'
    '!Sample_characteristics_ch1\t"tissue: tumor"\t"tissue: tumor"\t"tissue: normal"\t"tissue: normal"\n'
    '!series_matrix_table_begin\n' + ("# padding to exceed minimum size\n" * 10)
)
COUNTS = "GeneID\tGSM1\tGSM2\tGSM3\tGSM4\n1\t10\t20\t30\t40\n2\t5\t6\t7\t8\n" + "".join(
    f"{i}\t1\t2\t3\t4\n" for i in range(3, 60))


def test_timeout_then_success_retries_with_backoff(tmp_path, monkeypatch):
    calls, sleeps = [], []
    payload = gz_bytes(COUNTS)

    def fake_get(url, **kw):
        calls.append((url, kw))
        if len(calls) == 1:
            raise requests.Timeout("read timed out")
        return FakeResp(200, payload)

    monkeypatch.setattr(m00.requests, "get", fake_get)
    monkeypatch.setattr(m00.time, "sleep", sleeps.append)
    dest = tmp_path / "counts.tsv.gz"
    ok, status = m00.download_file_with_status(
        "https://example.test/counts.gz", dest, retries=3, timeout=7,
        backoff_seconds=0.5, validator=m00.validate_gzip_integrity)
    assert (ok, status) == (True, 200)
    assert dest.read_bytes() == payload
    assert len(calls) == 2 and all(kw["timeout"] == 7 for _, kw in calls)
    assert sleeps == [0.5]
    assert not list(tmp_path.glob("*.part*"))


def test_persistent_500_bounded_and_preserves_existing_dest(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(m00.requests, "get",
                        lambda url, **kw: calls.append(url) or FakeResp(500, b"err"))
    monkeypatch.setattr(m00.time, "sleep", lambda s: None)
    dest = tmp_path / "counts.tsv.gz"
    dest.write_bytes(b"previous-good-download")
    ok, status = m00.download_file_with_status(
        "https://example.test/counts.gz", dest, retries=3, timeout=5,
        backoff_seconds=0)
    assert (ok, status) == (False, 500)
    assert len(calls) == 3  # bounded, no infinite loop
    assert dest.read_bytes() == b"previous-good-download"  # not clobbered
    assert not list(tmp_path.glob("*.part*"))
    assert m00.LAST_DOWNLOAD_ERROR["url"].endswith("counts.gz")
    assert m00.LAST_DOWNLOAD_ERROR["attempts"] == 3
    assert m00.LAST_DOWNLOAD_ERROR["error_class"] == "network"


def test_404_not_retried_and_429_retried(tmp_path, monkeypatch):
    calls = []
    seq = [FakeResp(429, b"slow down", {"Retry-After": "0"}), FakeResp(200, gz_bytes(COUNTS))]
    monkeypatch.setattr(m00.requests, "get", lambda url, **kw: calls.append(url) or seq.pop(0))
    monkeypatch.setattr(m00.time, "sleep", lambda s: None)
    ok, _ = m00.download_file_with_status(
        "https://example.test/c.gz", tmp_path / "c.gz", retries=3,
        backoff_seconds=0, validator=m00.validate_gzip_integrity)
    assert ok and len(calls) == 2

    calls.clear()
    monkeypatch.setattr(m00.requests, "get",
                        lambda url, **kw: calls.append(url) or FakeResp(404, b"nope"))
    ok, status = m00.download_file_with_status(
        "https://example.test/c.gz", tmp_path / "d.gz", retries=3, backoff_seconds=0)
    assert (ok, status) == (False, 404) and len(calls) == 1
    assert not (tmp_path / "d.gz").exists()


def test_corrupt_gzip_rejected_and_cleaned(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(m00.requests, "get",
                        lambda url, **kw: calls.append(url) or FakeResp(200, b"not gzip" * 50))
    monkeypatch.setattr(m00.time, "sleep", lambda s: None)
    dest = tmp_path / "counts.tsv.gz"
    ok, _ = m00.download_file_with_status(
        "https://example.test/counts.gz", dest, retries=2, backoff_seconds=0,
        validator=m00.validate_gzip_integrity)
    assert not ok and len(calls) == 2
    assert not dest.exists() and not list(tmp_path.glob("*.part*"))
    assert m00.LAST_DOWNLOAD_ERROR["error_class"] == "integrity"


def test_counts_header_validation():
    import io
    from pathlib import Path
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "c.gz"
        p.write_bytes(gz_bytes(COUNTS))
        m00.validate_counts_gzip_header(p)  # ok
        p.write_bytes(gz_bytes("GeneID\tGSM1\tGSM1\n1\t2\t3\n"))
        with pytest.raises(ValueError, match="duplicate"):
            m00.validate_counts_gzip_header(p)
        p.write_bytes(gz_bytes("hello world\nfoo bar\n"))
        with pytest.raises(ValueError):
            m00.validate_counts_gzip_header(p)


def _run_main(tmp_path, monkeypatch, counts_text=None, counts_body=None):
    run = tmp_path / "run"
    matrix_body = gz_bytes(MATRIX)
    body = counts_body if counts_body is not None else gz_bytes(counts_text or COUNTS)

    def fake_get(url, **kw):
        if "series_matrix" in url:
            return FakeResp(200, matrix_body)
        return FakeResp(200, body)

    monkeypatch.setattr(m00.requests, "get", fake_get)
    monkeypatch.setattr(m00.time, "sleep", lambda s: None)
    monkeypatch.setattr(sys, "argv", ["00", "--gse", "GSE99999", "--run-dir", str(run),
                                      "--download-retries", "2", "--download-backoff-seconds", "0"])
    return run


def test_main_gsm_mismatch_fails_with_counts_attribution(tmp_path, monkeypatch):
    bad = "GeneID\tGSM101\tGSM102\tGSM103\tGSM104\n1\t1\t2\t3\t4\n" + "".join(
        f"{i}\t1\t2\t3\t4\n" for i in range(2, 60))
    run = _run_main(tmp_path, monkeypatch, counts_text=bad)
    with pytest.raises(SystemExit) as ei:
        m00.main()
    assert ei.value.code not in (0, None)
    metrics = json.loads((run / "metrics/step0_0_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"
    assert "rnaseq_counts" in metrics["error_url"]  # counts, not Series Matrix
    assert "series_matrix" not in metrics["error_url"]
    state = json.loads((run / "run_state.json").read_text())
    assert state["steps"]["step0_0"]["status"] == "FAILED"


def test_main_partial_overlap_below_half_fails(tmp_path, monkeypatch):
    partial = "GeneID\tGSM1\tGSM101\tGSM102\tGSM103\n1\t1\t2\t3\t4\n" + "".join(
        f"{i}\t1\t2\t3\t4\n" for i in range(2, 60))
    run = _run_main(tmp_path, monkeypatch, counts_text=partial)
    with pytest.raises(SystemExit):
        m00.main()
    metrics = json.loads((run / "metrics/step0_0_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED" and "overlap" in metrics["error_message"].lower()


def test_main_corrupt_counts_gzip_fails_with_counts_attribution(tmp_path, monkeypatch):
    run = _run_main(tmp_path, monkeypatch, counts_body=b"corrupt" * 100)
    with pytest.raises(SystemExit):
        m00.main()
    metrics = json.loads((run / "metrics/step0_0_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"
    assert "rnaseq_counts" in metrics["error_url"]


def test_main_noninteger_counts_still_fail_closed(tmp_path, monkeypatch):
    bad = COUNTS.replace("1\t10\t20\t30\t40", "1\t10.5\t20\t30\t40")
    run = _run_main(tmp_path, monkeypatch, counts_text=bad)
    with pytest.raises(SystemExit):
        m00.main()
    metrics = json.loads((run / "metrics/step0_0_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"


def test_main_success_records_overlap_and_excludes_pairing_aliases(tmp_path, monkeypatch):
    run = _run_main(tmp_path, monkeypatch)
    m00.main()
    metrics = json.loads((run / "metrics/step0_0_metrics.json").read_text())
    assert metrics["qc_status"] == "PASS"
    assert metrics["counts_shape"]["samples_overlapping_metadata"] == 4
    cols = [c["column"] for c in metrics["candidate_pairing_columns"]]
    assert "tissue" not in cols and "source_name" not in cols


def test_pairing_detector_excludes_condition_aliases():
    df = pd.DataFrame({
        "sample_id": [f"GSM{i}" for i in range(6)],
        "condition": ["cancer"] * 3 + ["normal"] * 3,
        "tissue": ["tumor"] * 3 + ["normal"] * 3,
        "source_name": ["colon cancer"] * 3 + ["normal colon"] * 3,
        "donor": ["d1", "d2", "d3", "d1", "d2", "d3"],
    })
    for cond in ("condition", None):
        cols = [c["column"] for c in utils.detect_candidate_pairing_columns(df, "sample_id", cond)]
        assert "tissue" not in cols and "source_name" not in cols, (cond, cols)
        assert "donor" in cols, (cond, cols)


def test_download_config_env_and_defaults(monkeypatch):
    for k in ("GEO_DOWNLOAD_RETRIES", "GEO_DOWNLOAD_TIMEOUT", "GEO_DOWNLOAD_BACKOFF_SECONDS"):
        monkeypatch.delenv(k, raising=False)
    cfg = m00.resolve_download_config()
    assert 1 <= cfg["retries"] <= 5 and cfg["timeout"] > 0 and cfg["backoff_seconds"] >= 0
    monkeypatch.setenv("GEO_DOWNLOAD_RETRIES", "2")
    assert m00.resolve_download_config()["retries"] == 2
    assert m00.resolve_download_config(retries=4)["retries"] == 4  # CLI wins


def test_discover_multi_platform_retries_transient(tmp_path, monkeypatch):
    calls = []
    listing = b'<a href="GSE1-GPL111_series_matrix.txt.gz">x</a>'
    seq = [FakeResp(503, b"busy"), FakeResp(200, listing)]
    monkeypatch.setattr(m00.requests, "get", lambda url, **kw: calls.append(url) or seq.pop(0))
    monkeypatch.setattr(m00.time, "sleep", lambda s: None)
    assert m00.discover_multi_platform_matrices("https://x.test/matrix/", "GSE1") == [
        ("GPL111", "GSE1-GPL111_series_matrix.txt.gz")]
    assert len(calls) == 2
    monkeypatch.setattr(m00.requests, "get", lambda url, **kw: FakeResp(404, b""))
    assert m00.discover_multi_platform_matrices("https://x.test/matrix/", "GSE1") == []
