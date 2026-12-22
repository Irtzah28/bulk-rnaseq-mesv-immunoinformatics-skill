"""UniProt ID-mapping degradation fallback (found in final retest 2026-12-21).

idmapping/run POST hung >40s while uniprotkb/search answered in ~1s.
uniprot_map_batch must fall back to search, match by xref (not position),
and only fail when both endpoints fail.
"""
import importlib.util
import sys
from pathlib import Path
from unittest import mock

import pytest
import requests

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
spec = importlib.util.spec_from_file_location("target_prioritization", SCRIPTS / "04_target_prioritization.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


class FakeResp:
    def __init__(self, payload, status=200):
        self._payload = payload
        self.status_code = status

    def json(self):
        return self._payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(str(self.status_code))


ENTRY = {
    "primaryAccession": "P04637",
    "entryType": "UniProtKB reviewed (Swiss-Prot)",
    "organism": {"taxonId": 9606},
    "uniProtKBCrossReferences": [{"database": "GeneID", "id": "7157"}],
}


def test_idmapping_timeout_falls_back_to_search(monkeypatch):
    monkeypatch.setattr(mod.time, "sleep", lambda s: None)
    stats = {"failed_batches": 0, "api_retries": 0}
    with mock.patch.object(mod.requests, "post", side_effect=requests.ReadTimeout("hung")), \
         mock.patch.object(mod.requests, "get", return_value=FakeResp({"results": [ENTRY]})) as get:
        out = mod.uniprot_map_batch(["7157", "999999"], "GeneID", 9606, stats)
    assert [r["from"] for r in out] == ["7157"]
    assert out[0]["to"]["primaryAccession"] == "P04637"
    assert stats.get("search_fallback_batches") == 1
    query = get.call_args.kwargs["params"]["query"]
    assert "organism_id:9606" in query and "reviewed:true" in query


def test_both_endpoints_fail_is_fatal(monkeypatch):
    monkeypatch.setattr(mod.time, "sleep", lambda s: None)
    stats = {"failed_batches": 0, "api_retries": 0}
    with mock.patch.object(mod.requests, "post", side_effect=requests.ReadTimeout("hung")), \
         mock.patch.object(mod.requests, "get", side_effect=requests.ConnectionError("down")):
        with pytest.raises(RuntimeError, match="search fallback also failed"):
            mod.uniprot_map_batch(["7157"], "GeneID", 9606, stats)
    assert stats["failed_batches"] == 1
