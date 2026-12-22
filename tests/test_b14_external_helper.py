"""B-14: external helper incremental persistence, resume, exact ID/verdict handling."""
import csv

import pytest

from conftest import load_script

fx = load_script("fetch_external_screening.py")

NON_ALLERGEN = {"verdict": "Non-Allergen", "score_num": 0.0, "result": "no evidence",
                "comment": "", "best_hit": "", "lin80_pct": "-", "epi3d_pct": "-"}


def _seed(run):
    seq = run / "sequences"
    seq.mkdir(parents=True)
    (seq / "step2_3_mesv_constructs.fasta").write_text(">C1|adjuvant=none\nACDEFGHIKLMNPQRSTVWY\n")
    (seq / "step2_2c_selected_vaccine_epitopes.fasta").write_text(
        ">MHC-I_E1|x\nGILGFVFTL\n>MHC-II_E2|x\nACDEFGHIKLMNPQR\n")
    (seq / "step2_1d_curated_priority_targets.fasta").write_text(">P12345|GENE1\nACDEFGHIKLMNPQRSTVWY\n")
    return run


def _rows(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def test_crash_after_sections_persists_and_rerun_resumes(tmp_path, monkeypatch):
    run = _seed(tmp_path / "run")
    acp_calls = []

    def fake_acp(records, **kw):
        acp_calls.append([r[0] for r in records])
        return {rid: dict(NON_ALLERGEN) for rid, _ in records}

    monkeypatch.setattr(fx, "query_allercatpro", fake_acp)
    monkeypatch.setattr(fx, "query_iedb_mhci_immunogenicity",
                        lambda peps, **kw: (_ for _ in ()).throw(RuntimeError("IEDB down")))
    with pytest.raises(RuntimeError, match="IEDB down"):
        fx.run_fetch(run)
    tables = run / "tables"
    # Every completed AllerCatPro section persisted despite the IEDB crash.
    assert _rows(tables / "step2_4_external_server_scores.csv")[0]["construct_id"] == "C1"
    epi = _rows(tables / "step2_2c_external_server_scores.csv")
    assert [r["epitope_id"] for r in epi] == ["MHC-I_E1", "MHC-II_E2"]
    assert all(r["allergenicity_verdict"] == "Non-Allergen" for r in epi)
    assert _rows(tables / "step2_1c_external_server_scores.csv")[0]["uniprot_id"] == "P12345"
    assert len(acp_calls) == 3

    # Rerun: AllerCatPro sections served from cache (no re-query), IEDB retried.
    acp_calls.clear()
    monkeypatch.setattr(fx, "query_iedb_mhci_immunogenicity",
                        lambda peps, **kw: {"GILGFVFTL": 0.25})
    summary = fx.run_fetch(run)
    assert acp_calls == []
    epi = _rows(tables / "step2_2c_external_server_scores.csv")
    assert epi[0]["iedb_immunogenicity_score"] == "0.25000"
    assert summary["errors"] == []

    # Changed sequence under same ID must not reuse stale cached verdict.
    (run / "sequences/step2_3_mesv_constructs.fasta").write_text(
        ">C1|adjuvant=none\nWWWWACDEFGHIKLMNPQRSTVWY\n")
    fx.run_fetch(run)
    assert acp_calls == [["C1"]]


def test_empty_and_missing_inputs_clean(tmp_path, monkeypatch):
    run = tmp_path / "run"
    (run / "sequences").mkdir(parents=True)
    (run / "sequences/step2_3_mesv_constructs.fasta").write_text("")
    # other two FASTAs missing entirely
    monkeypatch.setattr(fx, "query_allercatpro",
                        lambda *a, **kw: (_ for _ in ()).throw(AssertionError("queried")))
    summary = fx.run_fetch(run)
    assert summary["construct_rows"] == [] and summary["epitope_rows"] == []
    assert summary["target_rows"] == []
    for name in ("step2_4_external_server_scores.csv",
                 "step2_2c_external_server_scores.csv",
                 "step2_1c_external_server_scores.csv"):
        path = run / "tables" / name
        assert path.exists() and _rows(path) == []
        assert path.read_text().strip()  # header present
    assert summary["warnings"]


def test_exact_id_mapping_no_position_fallback(monkeypatch):
    class Resp:
        text = '<a href="AllerCatPro2_prediction_1.csv">csv</a>'
        url = "https://example.test/"

        def raise_for_status(self):
            pass

    class CsvResp:
        text = ("Protein,Result,Comment,Best known allergen hit name,"
                "% identity linear 80 aa window,% identity 3D epitope\n"
                "SOMEONE_ELSE,no evidence,,-,-,-\n")

        def raise_for_status(self):
            pass

    monkeypatch.setattr(fx.requests, "post", lambda *a, **kw: Resp())
    monkeypatch.setattr(fx.requests, "get", lambda *a, **kw: CsvResp())
    monkeypatch.setattr(fx.time, "sleep", lambda s: None)
    with pytest.raises(RuntimeError, match="exact|C1"):
        fx.query_allercatpro([("C1", "ACDEFGHIK")], retries=1)


def test_duplicate_returned_ids_rejected(monkeypatch):
    class Resp:
        text = '<a href="AllerCatPro2_prediction_1.csv">csv</a>'
        url = "https://example.test/"

        def raise_for_status(self):
            pass

    row = "C1,no evidence,,-,-,-\n"
    class CsvResp:
        text = ("Protein,Result,Comment,Best known allergen hit name,"
                "% identity linear 80 aa window,% identity 3D epitope\n" + row + row)

        def raise_for_status(self):
            pass

    monkeypatch.setattr(fx.requests, "post", lambda *a, **kw: Resp())
    monkeypatch.setattr(fx.requests, "get", lambda *a, **kw: CsvResp())
    with pytest.raises(RuntimeError, match="duplicate"):
        fx.query_allercatpro([("C1", "ACDEFGHIK")], retries=1)


@pytest.mark.parametrize("result,expected", [
    ("no evidence", "Non-Allergen"),
    ("No evidence of allergenicity", "Non-Allergen"),
    ("strong evidence", "Allergen"),
    ("weak evidence", "Allergen"),
    ("evidence of allergenicity", "Allergen"),
    ("", "NOT_EVALUATED"),
    ("unknown", "NOT_EVALUATED"),
    ("inconclusive - manual review", "NOT_EVALUATED"),
    ("no evidence found but strong hit", "NOT_EVALUATED"),
])
def test_allergen_verdict_exact_vocabulary(result, expected):
    out = fx._normalize_allercatpro_row({"Result": result})
    assert out["verdict"] == expected


def test_ambiguous_verdict_persisted_not_allergen_and_error(tmp_path, monkeypatch):
    run = _seed(tmp_path / "run")
    ambiguous = dict(NON_ALLERGEN, verdict="NOT_EVALUATED", result="inconclusive")
    monkeypatch.setattr(fx, "query_allercatpro",
                        lambda records, **kw: {rid: dict(ambiguous) for rid, _ in records})
    monkeypatch.setattr(fx, "query_iedb_mhci_immunogenicity",
                        lambda peps, **kw: {"GILGFVFTL": 0.1})
    summary = fx.run_fetch(run)
    rows = _rows(run / "tables/step2_4_external_server_scores.csv")
    assert rows[0]["allergenicity_status"] == "NOT_EVALUATED"
    assert summary["errors"] and "NOT_EVALUATED" in summary["errors"][0]


def test_allercatpro_batch_persisted_before_later_batch_crash(monkeypatch):
    class Resp:
        def __init__(self, text):
            self.text = text
            self.url = "https://example.test/"

        def raise_for_status(self):
            pass

    posts = []

    def fake_post(*a, **kw):
        posts.append(1)
        if len(posts) == 1:
            return Resp('<a href="AllerCatPro2_prediction_1.csv">csv</a>')
        raise RuntimeError("server died")

    class CsvResp:
        text = ("Protein,Result,Comment,Best known allergen hit name,"
                "% identity linear 80 aa window,% identity 3D epitope\n"
                "C1,no evidence,,-,-,-\n")

        def raise_for_status(self):
            pass

    monkeypatch.setattr(fx.requests, "post", fake_post)
    monkeypatch.setattr(fx.requests, "get", lambda *a, **kw: CsvResp())
    monkeypatch.setattr(fx.time, "sleep", lambda s: None)
    persisted = []
    with pytest.raises(RuntimeError):
        fx.query_allercatpro([("C1", "ACDE"), ("C2", "FGHI")], batch_size=1,
                             retries=1, on_batch=persisted.append)
    assert len(persisted) == 1 and persisted[0]["C1"]["verdict"] == "Non-Allergen"
