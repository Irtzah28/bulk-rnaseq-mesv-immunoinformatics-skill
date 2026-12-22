"""B-08: empty surfaceome must fail closed; species identity never falls back.

Surface accessibility is the premise of the pipeline: with no Tier 1/2
targets the Stage 2 handoff is empty + FAILED, never intracellular proteins.
Entrez IDs overlap across species, so taxon/organism/build must be validated
and consistent -- no human (9606/hsapiens/GRCh38) silent fallback anywhere.
"""
import gzip
import json
import sys
import types
from datetime import datetime, timezone
from pathlib import Path

import pytest

from conftest import load_script

m00 = load_script("00_fetch_geo.py")
m03 = load_script("03_differential_expression.py")
m04 = load_script("04_target_prioritization.py")
m05 = load_script("05_pathway_enrichment.py")
m06 = load_script("06_ectodomain_extraction.py")


@pytest.fixture(autouse=True)
def _no_literature_network(monkeypatch):
    fake = types.ModuleType("literature_grounding")
    fake.attach_step_grounding = lambda *a, **k: None
    fake.update_summary_with_literature = lambda *a, **k: None
    monkeypatch.setitem(sys.modules, "literature_grounding", fake)


def _entry(acc, symbol, tier_num, surface_tier, surface_class, seq, tm=0, ec=0, signal=False):
    return {
        "uniprot_id": acc, "reviewed_swissprot": True, "taxon_id": 9606,
        "gene_symbol": symbol, "protein_name": symbol,
        "subcellular_location": surface_class, "surface_tier": surface_tier,
        "tier_num": tier_num, "surface_class": surface_class,
        "is_surface_accessible": tier_num in (1, 2),
        "transmembrane_helices": tm, "ec_domain_count": 1 if ec else 0,
        "max_ec_domain_len": ec, "has_signal_peptide": signal,
        "is_gpi_anchored": False, "taa_keyword_hits": "",
        "protein_length_aa": len(seq), "sequence": seq,
    }


def _run04(tmp_path, monkeypatch, specs, extra_args=()):
    """specs: list of (gene_id, entry). Returns (run_dir, exit_code)."""
    run = tmp_path / "run"
    (run / "tables").mkdir(parents=True)
    (run / "metrics").mkdir()
    (run / "metrics/step0_0_metrics.json").write_text(
        json.dumps({"suggested_taxon_id": 9606, "genome_build": "GRCh38.p13"}))
    rows = ["gene_id,gene_symbol,log2FoldChange,padj,baseMean"]
    for gid, e in specs:
        rows.append(f"{gid},{e['gene_symbol']},3.0,0.001,500")
    (run / "tables/step1_3_significant_degs.csv").write_text("\n".join(rows) + "\n")
    cache = {
        "cache_schema_version": 2, "taxon_id": 9606,
        "created_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "entry_count": len(specs),
        "entries": {e["uniprot_id"]: e for _, e in specs},
        "by_gene_id": {gid: e["uniprot_id"] for gid, e in specs},
        "by_ensembl": {}, "by_gene_name": {e["gene_symbol"]: e["uniprot_id"] for _, e in specs},
    }
    cache_path = tmp_path / "cache.json.gz"
    with gzip.open(cache_path, "wt") as f:
        json.dump(cache, f)
    monkeypatch.setattr(sys, "argv", ["04", "--run-dir", str(run),
                                      "--uniprot-cache-path", str(cache_path), *extra_args])
    try:
        m04.main()
        code = 0
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 1
    return run, code


INTRA = ("111", _entry("P00001", "INTRA1", 4, "Intracellular", "Intracellular", "M" + "A" * 59))
TIER1 = ("222", _entry("P22223", "CDH3", 1, "Tier_1_Surface", "Transmembrane_Surface",
                       "M" + "C" * 79, tm=1, ec=50))
TIER2 = ("333", _entry("P09544", "WNT2", 2, "Tier_2_Secreted", "Secreted_Extracellular",
                       "M" + "L" * 19 + "W" * 60, signal=True))


def test_empty_surfaceome_empty_handoff_failed_no_intracellular(tmp_path, monkeypatch):
    run, code = _run04(tmp_path, monkeypatch, [INTRA])
    assert code != 0
    fasta = (run / "tables/step1_4_target_proteins.fasta").read_text()
    assert fasta == "" and "INTRA1" not in fasta
    metrics = json.loads((run / "metrics/step1_4_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"
    assert metrics["handoff_status"] == "EMPTY_NO_QUALIFYING_SURFACEOME_TARGETS"
    assert metrics["annotation_stats"]["handoff_tier1_count"] == 0
    assert metrics["annotation_stats"]["handoff_tier2_secreted_count"] == 0
    state = json.loads((run / "run_state.json").read_text())
    assert state["steps"]["step1_4"]["status"] == "FAILED"


def test_intracellular_fallback_only_via_stamped_override(tmp_path, monkeypatch):
    run, code = _run04(tmp_path, monkeypatch, [INTRA],
                       extra_args=("--allow-intracellular-fallback",))
    assert code == 0
    fasta = (run / "tables/step1_4_target_proteins.fasta").read_text()
    assert "INTRA1" in fasta and "NON_PUBLICATION_INTL_FALLBACK=1" in fasta
    metrics = json.loads((run / "metrics/step1_4_metrics.json").read_text())
    assert metrics["handoff_status"] == "NON_PUBLICATION_INTL_FALLBACK_OVERRIDE"
    assert metrics["qc_status"] == "WARN"
    assert any("NON_PUBLICATION" in w for w in metrics["warnings"])


def test_human_tier1_tier2_handoff_unchanged(tmp_path, monkeypatch):
    run, code = _run04(tmp_path, monkeypatch, [TIER1, TIER2, INTRA])
    assert code == 0
    headers = [l for l in (run / "tables/step1_4_target_proteins.fasta")
               .read_text().splitlines() if l.startswith(">")]
    assert len(headers) == 2  # intracellular never in surfaceome handoff
    assert any(h.startswith(">P09544|WNT2|tier=Tier_2_Secreted|") for h in headers)
    assert any(h.startswith(">P22223|CDH3|tier=Tier_1_Surface|") for h in headers)
    assert not any("NON_PUBLICATION" in h for h in headers)
    metrics = json.loads((run / "metrics/step1_4_metrics.json").read_text())
    assert metrics["qc_status"] == "PASS" and metrics["handoff_status"] == "READY"
    assert metrics["annotation_stats"]["handoff_tier1_count"] == 1
    assert metrics["annotation_stats"]["handoff_tier2_secreted_count"] == 1


# --- species / taxon validation ---

def test_04_taxon_unknown_or_conflicting_fails_no_human_fallback(tmp_path):
    with pytest.raises(ValueError, match="Refusing to default to human"):
        m04.resolve_taxon_id(tmp_path, None)
    (tmp_path / "metrics").mkdir()
    (tmp_path / "metrics/step0_0_metrics.json").write_text(
        json.dumps({"suggested_taxon_id": 10090, "genome_build": "GRCm39"}))
    assert m04.resolve_taxon_id(tmp_path, None) == 10090
    with pytest.raises(ValueError, match="mismatch"):
        m04.resolve_taxon_id(tmp_path, 9606)  # CLI human vs mouse dataset


def test_04_ensembl_prefix_must_match_taxon():
    m04.validate_ensembl_prefix_taxon(["ENSG00000123456"], 9606)
    with pytest.raises(ValueError, match="does not match"):
        m04.validate_ensembl_prefix_taxon(["ENSMUSG00000123456"], 9606)


def test_05_organism_unknown_or_conflicting_fails_no_hsapiens_fallback(tmp_path):
    with pytest.raises(ValueError, match="Refusing to default"):
        m05.resolve_organism(tmp_path, None)
    (tmp_path / "metrics").mkdir()
    (tmp_path / "metrics/step0_0_metrics.json").write_text(json.dumps(
        {"suggested_taxon_id": 10090, "suggested_gprofiler_organism": "mmusculus"}))
    assert m05.resolve_organism(tmp_path, None) == "mmusculus"
    with pytest.raises(ValueError, match="mismatch"):
        m05.resolve_organism(tmp_path, "hsapiens")


def test_00_only_own_species_build():
    assert m00.expected_counts_build("Homo sapiens", "GSE1") == (
        "GRCh38.p13", "GSE1_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    assert m00.expected_counts_build("Mus musculus", "GSE1")[0] == "GRCm39"
    for org in ("Rattus norvegicus", None, "Unknown"):
        with pytest.raises(ValueError, match="refusing to substitute"):
            m00.expected_counts_build(org, "GSE1")
    m00.validate_species_build("Mus musculus", "GRCm39")
    with pytest.raises(ValueError, match="mismatch"):
        m00.validate_species_build("Mus musculus", "GRCh38.p13")


def test_00_mixed_organisms_rejected(tmp_path):
    matrix = tmp_path / "m.txt.gz"
    with gzip.open(matrix, "wt") as f:
        f.write('!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
                '!Sample_organism_ch1\t"Homo sapiens"\t"Mus musculus"\n'
                '!series_matrix_table_begin\n')
    with pytest.raises(ValueError, match="Mixed organisms"):
        m00.parse_series_matrix(matrix)


def test_00_mouse_dataset_never_accepts_human_build(tmp_path, monkeypatch):
    run = tmp_path / "run0"
    matrix = ('!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\n'
              '!Sample_organism_ch1\t"Mus musculus"\t"Mus musculus"\t"Mus musculus"\n'
              '!series_matrix_table_begin\n')

    def dl_status(url, dest):
        with gzip.open(dest, "wt") as f:
            f.write(matrix)
        return True, 200

    def dl(url, dest):  # only the WRONG (human) build "exists"
        if "GRCh38" not in url:
            return False
        with gzip.open(dest, "wt") as f:
            f.write("gene\tGSM1\tGSM2\tGSM3\n1\t10\t20\t30\n")
        return True

    monkeypatch.setattr(m00, "download_file_with_status", dl_status)
    monkeypatch.setattr(m00, "download_file", dl)
    monkeypatch.setattr(sys, "argv", ["00", "--gse", "GSE99999", "--run-dir", str(run)])
    with pytest.raises(SystemExit):
        m00.main()
    metrics = json.loads((run / "metrics/step0_0_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"
    assert not (run / "data/GSE99999_raw_counts.tsv").exists()


def test_03_taxon_conflicts_and_unknown():
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        run = Path(td)
        assert m03.resolve_taxon_id(run, None, ["12345"]) is None  # caller must fail
        assert m03.resolve_taxon_id(run, None, ["ENSG00000123456"]) == 9606
        with pytest.raises(ValueError, match="mismatch"):
            m03.resolve_taxon_id(run, 9606, ["ENSMUSG00000123456"])
        (run / "metrics").mkdir()
        (run / "metrics/step0_0_metrics.json").write_text(
            json.dumps({"suggested_taxon_id": 10090, "genome_build": "GRCm39"}))
        with pytest.raises(ValueError, match="mismatch"):
            m03.resolve_taxon_id(run, 9606, ["12345"])


class _Resp:
    def __init__(self, hits):
        self._hits = hits

    def raise_for_status(self):
        pass

    def json(self):
        return self._hits


def test_03_mygene_requires_taxon_and_validates_returned_taxid(tmp_path, monkeypatch):
    calls = []

    def fake_post(url, json=None, timeout=None):
        calls.append(json)
        return _Resp([{"query": "12345", "symbol": "MouseGene",
                       "type_of_gene": "protein-coding", "taxid": 10090, "_score": 9}])

    monkeypatch.setattr(m03.requests, "post", fake_post)
    with pytest.raises(ValueError, match="species='all'"):
        m03.map_ids_to_gene_symbols(["12345"], "entrez_id", None, tmp_path / "c1", [])
    assert calls == []  # never queried unscoped

    warnings = []
    id2sym, *_ = m03.map_ids_to_gene_symbols(
        ["12345"], "entrez_id", 9606, tmp_path / "c2", warnings)
    assert id2sym["12345"] == "12345"  # mouse hit rejected, ID retained
    assert calls[-1]["species"] == "9606" and calls[-1]["scopes"] == "entrezgene"
    assert any("rejected" in w for w in warnings)


def test_03_mygene_human_hit_accepted_and_wrong_taxid_cache_ignored(tmp_path, monkeypatch):
    cache_dir = tmp_path / "cache"
    cache_dir.mkdir()
    (cache_dir / "step1_3_mygene_symbols.json").write_text(json.dumps(
        {"9606:7157": {"symbol": "MouseTp53", "type_of_gene": "protein-coding", "taxid": 10090}}))

    def fake_post(url, json=None, timeout=None):
        return _Resp([{"query": "7157", "symbol": "TP53",
                       "type_of_gene": "protein-coding", "taxid": 9606, "_score": 9}])

    monkeypatch.setattr(m03.requests, "post", fake_post)
    id2sym, *_ = m03.map_ids_to_gene_symbols(["7157"], "entrez_id", 9606, cache_dir, [])
    assert id2sym["7157"] == "TP53"


def test_06_empty_handoff_fasta_failed_metrics(tmp_path, monkeypatch):
    run = tmp_path / "run6"
    (run / "tables").mkdir(parents=True)
    (run / "tables/step1_4_target_proteins.fasta").write_text("")
    monkeypatch.setattr(sys, "argv", ["06", "--run-dir", str(run)])
    with pytest.raises(SystemExit):
        m06.main()
    metrics = json.loads((run / "metrics/step2_1a_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"
    assert metrics["handoff_status"] == "FAILED_EMPTY_INPUT"
    state = json.loads((run / "run_state.json").read_text())
    assert state["steps"]["step2_1a"]["status"] == "FAILED"
