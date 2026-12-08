"""Regression test for stable auxiliary dosage sums across Python hash seeds.

The synthetic fixture deliberately mixes large and small positive CN values so
ordinary unordered floating-point summation can lose the small contributions.
Only temporary files are written. No patient inputs are required.
"""
import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


BUILDER = Path(__file__).with_name("build_gene_features.py")


def table(path, rows, delimiter=","):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


class GeneSumReproducibilityTests(unittest.TestCase):
    def test_auxiliary_sums_are_accurate_and_seed_independent(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "raw"
            source.mkdir()
            table(source / "analysis_cohort.csv", [{"id": "DO1", "raw_cn": 2}])
            table(source / "pcawg_ecdna_master.csv", [{
                "icgc_donor_id": "DO1", "All_genes": "A;B;C", "Oncogenes": "A;B;C",
                "n_ecDNA_rows": 1, "ecdna_oncogene_n_overall": 3,
            }])
            table(source / "aggregated_results_ecDNA_only.csv", [{
                "Sample name": "DO1-SP1", "Classification": "ecDNA",
                "Feature ID": "DO1-SP1_amplicon1_ecDNA_1",
                "All genes": "['A','B','C']", "Oncogenes": "['A','B','C']",
                "Reference version": "GRCh37",
            }])
            table(source / "69c7636c40f4f4420b9f6cd6_gene_list.tsv", [{
                "sample_name": "DO1-SP1", "amplicon_number": "amplicon1",
                "feature": "ecDNA_1", "gene": symbol, "gene_cn": cn,
                "is_canonical_oncogene": "True", "truncated": "False", "ncbi_id": symbol,
            } for symbol, cn in [("A", 10000000000000000), ("B", 1), ("C", 1)]], "\t")
            table(source / "Cosmic_CancerGeneCensus_v104_GRCh37.tsv", [{
                "GENE_SYMBOL": symbol, "ROLE_IN_CANCER": "oncogene", "TIER": "1", "SYNONYMS": "",
            } for symbol in "ABC"], "\t")
            baseline = None
            for seed in (1, 2, 17):
                out = root / f"seed{seed}"
                env = os.environ.copy()
                env["PYTHONHASHSEED"] = str(seed)
                result = subprocess.run(
                    [sys.executable, str(BUILDER), "--source-dir", str(source), "--output-dir", str(out)],
                    env=env, capture_output=True, text=True, timeout=30, check=False,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                with (out / "gene_features_by_donor.csv").open() as handle:
                    donor = next(csv.DictReader(handle))
                self.assertEqual(int(donor["cgc_oncogene_n"]), 3)
                self.assertEqual(float(donor["log2p1_cgc_oncogene_n"]), 2)
                for prefix in ("source_oncogene", "cgc_oncogene", "cgc_tier1_oncogene"):
                    self.assertEqual(float(donor[prefix + "_cn_sum"]), 10000000000000002.0)
                csv_outputs = {f.name: f.read_bytes() for f in out.glob("*.csv")}
                if baseline is None:
                    baseline = csv_outputs
                else:
                    self.assertEqual(csv_outputs, baseline)


if __name__ == "__main__":
    unittest.main()
