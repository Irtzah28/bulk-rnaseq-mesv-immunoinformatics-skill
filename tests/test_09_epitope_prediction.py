import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "09_epitope_prediction.py"
SPEC = importlib.util.spec_from_file_location("epitope_prediction", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class EpitopePredictionTests(unittest.TestCase):
    def test_parse_length_ranges(self):
        self.assertEqual(MODULE.parse_length_range("8-11", 8, 15), [8, 11])
        with self.assertRaises(SystemExit):
            MODULE.parse_length_range("7-16", 8, 15)

    def test_fasta_qc_rejects_short_and_invalid_sequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.fasta"
            path.write_text(">short\nACD\n>bad\n" + ("A" * 29) + "X" * 2 + "\n", encoding="utf-8")
            with self.assertRaises(SystemExit):
                MODULE.fasta_records(path)

    def test_parse_mhc_i_peptide_table(self):
        payload = {
            "results": [{
                "type": "peptide_table",
                "table_columns": [
                    {"name": "sequence_number"},
                    {"name": "peptide"},
                    {"name": "start"},
                    {"name": "end"},
                    {"name": "length"},
                    {"name": "allele"},
                    {"name": "netmhcpan_el_score"},
                    {"name": "netmhcpan_el_percentile"},
                ],
                "table_data": [[1, "SIINFEKL", 1, 9, 9, "HLA-A*02:01", 0.5, 1.2]],
            }]
        }
        record_map = {
            1: {
                "record_id": "P12345",
                "description": "P12345|GENE|ensg=ENSG00000000001",
            }
        }
        rows = MODULE.parse_peptide_table(payload, "mhci", record_map)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["epitope"], "SIINFEKL")
        self.assertEqual(rows[0]["epitope_type"], "MHC-I")
        self.assertEqual(rows[0]["parent_id"], "P12345")
        self.assertEqual(rows[0]["gene"], "GENE")

    def test_split_csv(self):
        self.assertEqual(MODULE.split_csv("HLA-A*02:01, HLA-A*03:01"), [
            "HLA-A*02:01",
            "HLA-A*03:01",
        ])

    def test_predictor_metadata_records_versioned_display_name(self):
        metadata = {
            "version": "0.1",
            "predictors": [{
                "short_name": "netmhcpan_el",
                "display_name": "NetMHCpan 4.1 EL (recommended epitope predictor-2023.09)",
            }],
        }
        self.assertEqual(
            MODULE.predictor_display_name(metadata, "netmhcpan_el"),
            "NetMHCpan 4.1 EL (recommended epitope predictor-2023.09)",
        )
        self.assertIsNone(MODULE.predictor_display_name(metadata, "unknown"))

    def test_default_alleles_match_iedb_human_reference_panels(self):
        self.assertEqual(len(MODULE.DEFAULT_MHC_I_ALLELES), 27)
        self.assertEqual(len(MODULE.DEFAULT_MHC_II_ALLELES), 27)
        self.assertIn("HLA-DQA1*05:01/DQB1*02:01", MODULE.DEFAULT_MHC_II_ALLELES)
        self.assertIn("HLA-DPA1*01:03/DPB1*04:01", MODULE.DEFAULT_MHC_II_ALLELES)

    def test_percentile_cutoffs_separate_prioritized_from_raw_rows(self):
        rows = [
            {"epitope_type": "MHC-I", "percentile_rank": 0.9},
            {"epitope_type": "MHC-I", "percentile_rank": 1.1},
            {"epitope_type": "MHC-II", "percentile_rank": 9.9},
            {"epitope_type": "MHC-II", "percentile_rank": 10.1},
            {"epitope_type": "MHC-I", "percentile_rank": None},
            {"epitope_type": "Linear-B-cell", "percentile_rank": None},
        ]
        annotated = MODULE.apply_percentile_rank_cutoffs(rows, 1.0, 10.0)
        self.assertEqual(
            [row["passes_percentile_rank_cutoff"] for row in annotated],
            [True, False, True, False, None, None],
        )
        self.assertEqual(annotated[0]["percentile_rank_cutoff"], 1.0)
        self.assertEqual(annotated[2]["percentile_rank_cutoff"], 10.0)

    def test_long_bcell_region_becomes_bounded_peptide_candidates(self):
        sequence = "A" * 127
        residue_rows = []
        for position, residue in enumerate(sequence, start=1):
            assigned = "E" if 5 <= position <= 126 else "n"
            score = 0.2 if assigned == "E" else 0.1
            residue_rows.append([1, position, residue, score, 50.0, assigned])
        payload = {
            "results": [
                {
                    "type": "residue_table",
                    "table_columns": [
                        {"name": "sequence_number"},
                        {"name": "position"},
                        {"name": "residue"},
                        {"name": "bepipred_score"},
                        {"name": "bepipred_residue_relative_rank"},
                        {"name": "bepipred_assignment"},
                    ],
                    "table_data": residue_rows,
                },
                {
                    "type": "linear_epitope_table",
                    "table_columns": [
                        {"name": "sequence_number"},
                        {"name": "start"},
                        {"name": "end"},
                        {"name": "peptide_source"},
                        {"name": "peptide"},
                        {"name": "length"},
                        {"name": "bepipred3_score"},
                    ],
                    "table_data": [[1, 5, 126, "bepipred-3.0", "A" * 122, 122, 0.2]],
                },
                {
                    "type": "predictor_thresholds",
                    "table_columns": [{"name": "method"}, {"name": "threshold"}],
                    "table_data": [["bepipred-3.0", 0.1512]],
                },
            ],
        }
        record_map = {
            1: {
                "record_id": "P12345",
                "description": "P12345|GENE|ensg=ENSG00000000001",
                "sequence": sequence,
            }
        }
        rows, regions = MODULE.parse_bcell_result(
            payload, record_map, "bepipred-3.0", 8, 20, 10
        )
        self.assertEqual(len(regions), 1)
        self.assertEqual(regions[0]["length"], 122)
        self.assertGreater(len(rows), 0)
        self.assertLessEqual(len(rows), 10)
        self.assertTrue(all(8 <= row["length"] <= 20 for row in rows))
        self.assertTrue(all(row["epitope"] == sequence[row["start"] - 1:row["end"]] for row in rows))
        self.assertTrue(all(row["score"] == 0.2 for row in rows))
        self.assertTrue(all(row["api_threshold"] == 0.1512 for row in rows))
        self.assertEqual(regions[0]["api_threshold"], 0.1512)


if __name__ == "__main__":
    unittest.main()
