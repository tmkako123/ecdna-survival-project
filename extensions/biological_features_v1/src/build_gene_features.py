#!/usr/bin/env python3
"""Build outcome-blind, donor-level ecDNA gene features using Python stdlib.

Defaults are relative to the extension directory containing this script. The
cohort file supplies donor IDs and previously defined ecDNA status/CN only; no
survival time, event, or fitted-model output is used to construct features.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


SOURCE_NAMES = {
    "cohort": "analysis_cohort.csv",
    "master": "pcawg_ecdna_master.csv",
    "aggregate": "aggregated_results_ecDNA_only.csv",
    "gene_list": "69c7636c40f4f4420b9f6cd6_gene_list.tsv",
    "cgc": "Cosmic_CancerGeneCensus_v104_GRCh37.tsv",
}
MISSING = {"", "NA", "NaN", "nan", "null", "None"}


def read_table(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t" if path.suffix == ".tsv" else ","))


def write_table(path: Path, rows: list[dict], columns: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        if not rows:
            raise ValueError(f"Specify columns for empty output: {path}")
        columns = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def gene_list(value: str) -> set[str] | None:
    """Explicit [] is a known zero; absent annotation is unknown, not zero."""
    if value is None or value.strip() in MISSING:
        return None
    parsed = ast.literal_eval(value)
    if not isinstance(parsed, list) or any(not isinstance(v, str) or not v.strip() for v in parsed):
        raise ValueError(f"Invalid gene annotation list: {value!r}")
    return {v.strip() for v in parsed}


def finite_number(value: str, label: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Non-finite {label}: {value}")
    return result


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def union_if_complete(values: list[set[str] | None]) -> set[str] | None:
    return None if any(v is None for v in values) else set().union(*values)


def self_test() -> None:
    assert gene_list("[]") == set()
    assert gene_list("NA") is None
    assert gene_list("") is None
    assert gene_list("['EGFR', 'MYC', 'EGFR']") == {"EGFR", "MYC"}
    assert union_if_complete([set(), {"EGFR"}]) == {"EGFR"}
    assert union_if_complete([None, {"EGFR"}]) is None
    assert sum({"EGFR": max(3, 8), "MYC": 5}.values()) == 13


def run(args: argparse.Namespace) -> dict:
    self_test()
    source_dir = Path(args.source_dir).resolve()
    paths = {key: Path(getattr(args, key) or source_dir / name).resolve()
             for key, name in SOURCE_NAMES.items()}
    for key, path in paths.items():
        if not path.is_file():
            raise FileNotFoundError(f"Missing {key} input: {path}")
    out = Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)

    # Discard endpoint/clinical columns immediately. No outcomes enter features.
    cohort = [{"id": r["id"], "raw_cn": finite_number(r["raw_cn"], "cohort ecDNA CN")}
              for r in read_table(paths["cohort"])]
    ids = [r["id"] for r in cohort]
    if len(ids) != len(set(ids)):
        raise ValueError("Cohort donor IDs are not unique")
    if any(r["raw_cn"] < 0 for r in cohort):
        raise ValueError("Negative ecDNA CN in cohort")
    id_set = set(ids)
    master = {r["icgc_donor_id"]: {k: r.get(k, "") for k in
              ("Oncogenes", "All_genes", "n_ecDNA_rows", "ecdna_oncogene_n_overall")}
              for r in read_table(paths["master"])}
    if not id_set <= master.keys():
        raise ValueError("A cohort donor is absent from frozen master")

    all_aggregate = read_table(paths["aggregate"])
    features = {}
    by_donor = defaultdict(list)
    for raw in all_aggregate:
        donor = raw["Sample name"].split("-", 1)[0]
        if donor not in id_set or raw["Classification"] != "ecDNA":
            continue
        fid = raw["Feature ID"]
        if fid in features:
            raise ValueError(f"Duplicate ecDNA Feature ID: {fid}")
        features[fid] = {
            "id": donor, "feature_id": fid, "sample_name": raw["Sample name"],
            "all_genes": gene_list(raw["All genes"]),
            "source_oncogenes": gene_list(raw["Oncogenes"]),
            "reference_version": raw["Reference version"],
        }
        by_donor[donor].append(features[fid])
    for row in cohort:
        if (row["raw_cn"] > 0) != bool(by_donor[row["id"]]):
            raise ValueError(f"Frozen status vs source ecDNA presence mismatch: {row['id']}")

    cgc_rows = read_table(paths["cgc"])
    cgc = {r["GENE_SYMBOL"]: r for r in cgc_rows}
    if len(cgc) != len(cgc_rows):
        raise ValueError("CGC contains duplicate canonical symbols")
    cgc_onc = {g for g, r in cgc.items() if "oncogene" in r["ROLE_IN_CANCER"].lower()}
    cgc_tier1_onc = {g for g in cgc_onc if cgc[g]["TIER"] == "1"}
    synonyms = defaultdict(set)
    for g, r in cgc.items():
        for alias in r["SYNONYMS"].split(","):
            if alias.strip():
                synonyms[alias.strip()].add(g)

    gene_records = []
    feature_genes = defaultdict(dict)
    donor_genes = defaultdict(dict)
    for raw in read_table(paths["gene_list"]):
        fid = "_".join(raw[k] for k in ("sample_name", "amplicon_number", "feature"))
        if fid not in features:
            continue
        donor, gene = features[fid]["id"], raw["gene"]
        if gene in feature_genes[fid]:
            raise ValueError(f"Duplicate feature x gene: {fid}, {gene}")
        cn = finite_number(raw["gene_cn"], "gene CN")
        if cn <= 0:
            raise ValueError(f"Non-positive gene CN: {fid}, {gene}")
        if raw["is_canonical_oncogene"] not in ("True", "False"):
            raise ValueError("Unexpected source canonical-oncogene flag")
        source_onc = raw["is_canonical_oncogene"] == "True"
        record = {
            "id": donor, "feature_id": fid, "gene_symbol": gene, "gene_cn": cn,
            "truncated": raw["truncated"], "source_transcript_identifier": raw["ncbi_id"],
            "source_canonical_oncogene": int(source_onc),
            "cgc_exact_symbol": int(gene in cgc),
            "cgc_oncogene_exact_symbol": int(gene in cgc_onc),
            "cgc_tier1_oncogene_exact_symbol": int(gene in cgc_tier1_onc),
        }
        gene_records.append(record)
        feature_genes[fid][gene] = record
        if gene not in donor_genes[donor]:
            donor_genes[donor][gene] = {"cn": cn, "features": {fid}, "source_onc": source_onc}
        else:
            dg = donor_genes[donor][gene]
            if dg["source_onc"] != source_onc:
                raise ValueError(f"Conflicting source oncogene flags: {donor}, {gene}")
            dg["cn"] = max(dg["cn"], cn)
            dg["features"].add(fid)

    feature_qc = []
    for fid, f in features.items():
        observed = set(feature_genes[fid])
        observed_onc = {g for g, r in feature_genes[fid].items() if r["source_canonical_oncogene"]}
        for label, expected, actual in (("all_genes", f["all_genes"], observed),
                                        ("source_oncogenes", f["source_oncogenes"], observed_onc)):
            if expected is not None and expected != actual:
                raise ValueError(f"Aggregate vs gene table {label} mismatch: {fid}")
        feature_qc.append({
            "id": f["id"], "feature_id": fid, "sample_name": f["sample_name"],
            "reference_version": f["reference_version"],
            "all_gene_annotation_state": "missing" if f["all_genes"] is None else
                                         "explicit_empty" if not f["all_genes"] else "annotated",
            "oncogene_annotation_state": "missing" if f["source_oncogenes"] is None else
                                         "explicit_empty" if not f["source_oncogenes"] else "annotated",
            "gene_cn_record_n": len(observed),
        })

    donor_rows, donor_gene_rows = [], []
    for row in cohort:
        donor = row["id"]
        fs = by_donor[donor]
        allg = union_if_complete([f["all_genes"] for f in fs])
        sourceg = union_if_complete([f["source_oncogenes"] for f in fs])
        sets = {
            "all_genes": allg,
            "source_oncogene": sourceg,
            "cgc_gene": None if allg is None else allg & cgc.keys(),
            "cgc_oncogene": None if allg is None else allg & cgc_onc,
            "cgc_tier1_oncogene": None if allg is None else allg & cgc_tier1_onc,
        }
        positive = bool(fs)
        result = {"id": donor, "recorded_ecdna_positive": int(positive),
                  "gene_annotation_state": "recorded_negative_structural_zero" if not positive else
                                           "missing" if allg is None else
                                           "explicit_empty" if not allg else "annotated",
                  "gene_annotations_complete": int(allg is not None),
                  "source_oncogene_annotations_complete": int(sourceg is not None),
                  "ecdna_feature_n": len(fs),
                  "ecdna_tumor_sample_n": len({f["sample_name"] for f in fs})}
        for prefix, gs in sets.items():
            result[prefix + "_n"] = None if gs is None else len(gs)
            result["log2p1_" + prefix + "_n"] = None if gs is None else math.log2(1 + len(gs))
            if "oncogene" in prefix:
                # Sorted inputs and compensated summation make auxiliary dosage sums
                # stable across Python hash seeds; modeled gene counts are unchanged.
                vals = None if gs is None else [donor_genes[donor][g]["cn"] for g in sorted(gs)]
                result[prefix + "_cn_sum"] = None if vals is None else math.fsum(vals)
                result[prefix + "_cn_max"] = None if vals is None else max(vals, default=0)
        donor_rows.append(result)
        # The master converts [] to NA. Missing master strings on a source-known
        # empty donor are therefore expected, not evidence of missing annotation.
        for label, gs in (("All_genes", allg), ("Oncogenes", sourceg)):
            old = master[donor][label].strip()
            expected = set() if old in MISSING else {g.strip() for g in old.split(";") if g.strip()}
            if gs is not None and expected != gs:
                raise ValueError(f"Frozen-master union mismatch: {donor}, {label}")
        for gene, rec in sorted(donor_genes[donor].items()):
            donor_gene_rows.append({
                "id": donor, "gene_symbol": gene, "donor_gene_cn_max": rec["cn"],
                "n_ecdna_features_carrying_gene": len(rec["features"]),
                "source_canonical_oncogene": int(rec["source_onc"]),
                "cgc_exact_symbol": int(gene in cgc),
                "cgc_oncogene_exact_symbol": int(gene in cgc_onc),
                "cgc_tier1_oncogene_exact_symbol": int(gene in cgc_tier1_onc),
            })

    recurrence = Counter(r["gene_symbol"] for r in donor_gene_rows)
    symbol_audit = [{
        "gene_symbol": gene, "donor_n": count,
        "match_status": "exact_CGC_oncogene" if gene in cgc_onc else
                        "exact_CGC_other_role" if gene in cgc else "no_exact_CGC_symbol",
        "unapplied_synonym_candidates": ";".join(sorted(synonyms.get(gene, set()))) if gene not in cgc else "",
        "synonym_mapping_applied": 0,
        "source_oncogene": int(any(r["gene_symbol"] == gene and r["source_canonical_oncogene"]
                                    for r in donor_gene_rows)),
    } for gene, count in sorted(recurrence.items(), key=lambda p: (-p[1], p[0]))]

    positive_rows = [r for r in donor_rows if r["recorded_ecdna_positive"]]
    qc = {
        "cohort_donors": len(ids), "recorded_positive_donors": len(positive_rows),
        "recorded_negative_donors": len(ids) - len(positive_rows),
        "matched_ecdna_features": len(features), "matched_gene_feature_records": len(gene_records),
        "donor_gene_records": len(donor_gene_rows),
        "gene_bearing_donors": len({r["id"] for r in gene_records}),
        "gene_bearing_features": len({r["feature_id"] for r in gene_records}),
        "explicit_empty_all_gene_features": sum(f["all_genes"] == set() for f in features.values()),
        "explicit_empty_source_oncogene_features": sum(f["source_oncogenes"] == set() for f in features.values()),
        "positive_missing_all_gene_annotation": sum(not r["gene_annotations_complete"] for r in positive_rows),
        "positive_zero_all_genes": sum(r["all_genes_n"] == 0 for r in positive_rows),
        "positive_zero_source_oncogenes": sum(r["source_oncogene_n"] == 0 for r in positive_rows),
        "positive_zero_exact_cgc_oncogenes": sum(r["cgc_oncogene_n"] == 0 for r in positive_rows),
        "positive_missing_previous_enhancer_derived_oncogene_count": sum(
            master[r["id"]]["ecdna_oncogene_n_overall"] in MISSING for r in positive_rows),
        "CGC_gene_n": len(cgc), "CGC_oncogene_n": len(cgc_onc),
        "CGC_tier1_oncogene_n": len(cgc_tier1_onc),
        "aggregate_gene_table_reconciliation": "PASS", "master_gene_union_reconciliation": "PASS",
        "outcomes_used_to_construct_or_select_features": False,
        "alias_mappings_applied": 0,
    }
    inventory = [{"input_key": key, "input_path": str(path), "bytes": path.stat().st_size,
                  "sha256": sha256(path), "copy_destination_relative": "data/raw/gene/" + SOURCE_NAMES[key]}
                 for key, path in paths.items()]
    dictionary = []
    descriptions = {
        "id": "Frozen cohort donor identifier; donor extracted from sample name before first hyphen.",
        "recorded_ecdna_positive": "1 when raw_cn > 0, reconciled to at least one source ecDNA feature.",
        "gene_annotation_state": "Annotated or explicit-empty for positives; structural zero for recorded negatives; missing retained.",
        "gene_annotations_complete": "1 if every source ecDNA feature has an explicit All genes list, including [].",
        "source_oncogene_annotations_complete": "1 if every source ecDNA feature has an explicit Oncogenes list, including [].",
        "ecdna_feature_n": "Number of distinct source ecDNA features for donor.",
        "ecdna_tumor_sample_n": "Distinct source tumor samples contributing ecDNA features.",
    }
    for col in donor_rows[0]:
        description = descriptions.get(col)
        if description is None:
            core = col.replace("log2p1_", "")
            definition = "source canonical-oncogene annotation" if "source_oncogene" in col else \
                         "exact-symbol CGC tier 1 genes with role containing oncogene" if "cgc_tier1_oncogene" in col else \
                         "exact-symbol CGC tier 1/2 genes with role containing oncogene" if "cgc_oncogene" in col else \
                         "all exact-symbol CGC genes regardless of role" if "cgc_gene" in col else "all source-annotated genes"
            if core.endswith("_n"):
                description = f"Donor union count of {definition}; each gene counted once across features."
            else:
                description = f"{'Sum' if core.endswith('_sum') else 'Maximum'} across {definition}, after taking each gene's maximum CN across donor features."
            if col.startswith("log2p1_"):
                description = "log2(1 + count). " + description
        dictionary.append({"column": col, "description": description,
                           "zero_policy": "Explicit empty annotation or recorded-negative status yields structural zero; missing annotation stays blank." if col not in descriptions else "See description."})

    provenance = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sources": inventory, "builder_sha256": sha256(Path(__file__)),
        "gene_set": "COSMIC CGC v104 GRCh37, exact case-sensitive canonical symbols; role contains oncogene; tiers 1 and 2.",
        "feature_CN_aggregation": "For each donor and gene, maximum available gene_cn across ecDNA features. Sum/max only after that deduplication.",
        "zero_and_missing": "[] is explicitly no annotated genes. Missing annotations remain unknown. Recorded-negative donors inherit structural zero from frozen cohort; this does not independently prove adequate assay coverage.",
        "source_versus_CGC": "AmpliconClassifier source canonical-oncogene labels are a different gene set from CGC. Do not label source counts as COSMIC.",
        "alias_policy": "No synonym conversion. COSMIC synonyms can collide with distinct genes (GRIP1 versus NCOA2; POLH versus POLQ). Unmatched symbols are retained, and any synonym suggestions are audit-only. Exact symbol matching may undercount renamed CGC genes.",
        "functional_limit": "Copy number and annotation overlap do not demonstrate expression, protein activity, or functional oncogene dependence. Truncated genes are retained and flagged in long data; cargo count is not an intact-functional-oncogene count.",
        "selection_limit": "Recurrence counts are descriptive feasibility checks, not an outcome-screened gene selection. Any adaptive gene-identity feature screen belongs within training folds.",
        "outcome_access": "Only id and raw_cn are retained from cohort; no outcome values are consulted by the feature construction code.",
    }
    write_table(out / "gene_features_by_donor.csv", donor_rows)
    write_table(out / "ecdna_gene_feature_long.csv", gene_records)
    write_table(out / "ecdna_donor_gene_long.csv", donor_gene_rows)
    write_table(out / "gene_feature_annotation_qc.csv", feature_qc)
    write_table(out / "gene_symbol_match_audit.csv", symbol_audit)
    write_table(out / "gene_feature_data_dictionary.csv", dictionary)
    for filename, data in (("gene_feature_qc.json", qc), ("source_copy_inventory.json", inventory),
                           ("gene_feature_provenance.json", provenance)):
        (out / filename).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return qc


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", default=str(root / "data/raw/gene"))
    parser.add_argument("--output-dir", default=str(root / "data/processed/gene_features"))
    for key in SOURCE_NAMES:
        parser.add_argument("--" + key.replace("_", "-"), dest=key)
    args = parser.parse_args()
    print(json.dumps(run(args), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
