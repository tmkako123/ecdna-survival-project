#!/usr/bin/env python3
"""Build outcome-blind, donor-union FANTOM5/ecDNA features (Python stdlib).

First run: --source-root PCAWG --cohort analysis_cohort.csv --master master.csv
Later runs require only the self-contained data/raw/enhancer_inputs snapshots.
No survival outcomes are used in annotation, feature selection, or transforms.
"""
import argparse
import bisect
import csv
import hashlib
import json
import math
import shutil
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, fields=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def snapshot(source, dest, role):
    source, dest = Path(source), Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if source.resolve() != dest.resolve():
        shutil.copyfile(source, dest)
    return {"source_path": str(source.resolve()), "snapshot_path": str(dest.resolve()),
            "role": role, "bytes": dest.stat().st_size, "sha256": sha256(dest)}


def intervals(path):
    result = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip().split("\t")
            chrom = fields[0].removeprefix("chr")
            start, end = int(fields[1]), int(fields[2])
            if start < 0 or end <= start:
                raise ValueError(f"Invalid half-open BED interval: {path}: {line}")
            result.append((chrom, start, end))
    if not result:
        raise ValueError(f"No intervals in {path}")
    return result


def merge_intervals(raw):
    """Union 0-based half-open intervals; merge touching intervals too."""
    merged = []
    for chrom, start, end in sorted(set(raw)):
        if merged and chrom == merged[-1][0] and start <= merged[-1][2]:
            previous = merged[-1]
            merged[-1] = (chrom, previous[1], max(end, previous[2]))
        else:
            merged.append((chrom, start, end))
    return merged


def load_enhancers(path):
    by_chrom, ids = defaultdict(list), {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip().split("\t")
            chrom = fields[0].removeprefix("chr")
            start, end = int(fields[1]), int(fields[2])
            name = fields[3] if len(fields) > 3 else f"{chrom}:{start}-{end}"
            if start < 0 or end <= start:
                raise ValueError(f"Invalid enhancer interval: {line}")
            if name in ids:
                if ids[name] != (chrom, start, end):
                    raise ValueError(f"Enhancer ID has conflicting coordinates: {name}")
                continue
            ids[name] = (chrom, start, end)
            by_chrom[chrom].append((start, end, name))
    index = {}
    for chrom, rows in by_chrom.items():
        rows.sort()
        index[chrom] = (rows, [x[0] for x in rows], max(e - s for s, e, _ in rows))
    return index, ids


def overlaps(query, index):
    hits, clipped = set(), []
    for chrom, start, end in query:
        if chrom not in index:
            continue
        records, starts, max_length = index[chrom]
        lo = bisect.bisect_left(starts, start - max_length)
        hi = bisect.bisect_left(starts, end)
        for e_start, e_end, name in records[lo:hi]:
            if e_end > start and e_start < end:
                hits.add(name)
                clipped.append((chrom, max(start, e_start), min(end, e_end)))
    covered = sum(end - start for _, start, end in merge_intervals(clipped))
    return hits, covered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--cohort", type=Path)
    parser.add_argument("--master", type=Path)
    args = parser.parse_args()
    raw = args.stage / "data/raw/enhancer_inputs"
    processed = args.stage / "data/processed"
    qc_dir = args.stage / "results/feature_qc"
    manifest = []
    if args.source_root:
        if not args.cohort or not args.master:
            parser.error("First run requires --cohort and --master")
        for source, name, role in [
            (args.cohort, "analysis_cohort.csv", "Frozen cohort membership; no outcomes used"),
            (args.master, "pcawg_ecdna_master.csv", "Frozen ecDNA status and previous annotation audit"),
            (args.source_root / "enhancer_mapping/ecdna_fantom5_enhancer_counts.csv",
             "ecdna_fantom5_enhancer_counts.csv", "Legacy exact-feature annotation manifest and count cross-check"),
            (args.source_root / "enhancer_mapping/fantom5_hg19_permissive_enhancers.nochr.sorted.bed",
             "fantom5_hg19_permissive_enhancers.nochr.sorted.bed", "FANTOM5 permissive hg19 reference enhancer atlas"),
        ]:
            manifest.append(snapshot(source, raw / name, role))

    cohort = read_csv(raw / "analysis_cohort.csv")
    master = {x["icgc_donor_id"]: x for x in read_csv(raw / "pcawg_ecdna_master.csv")}
    if len(cohort) != len({x["id"] for x in cohort}):
        raise ValueError("Duplicated donor IDs in cohort")
    positives = {x["id"] for x in cohort if float(x["raw_cn"]) > 0}
    for person in cohort:
        donor = person["id"]
        if donor not in master:
            raise ValueError(f"Cohort donor absent from master: {donor}")
        if (int(master[donor]["ecDNA_status"]) == 1) != (donor in positives):
            raise ValueError(f"ecDNA status / positive CN mismatch: {donor}")

    legacy = read_csv(raw / "ecdna_fantom5_enhancer_counts.csv")
    negatives = {x["id"] for x in cohort} - positives
    negative_conflicts = {x["icgc_donor_id"] for x in legacy} & negatives
    if negative_conflicts:
        raise ValueError("Recorded negatives have ecDNA features in annotation source: "
                         + ", ".join(sorted(negative_conflicts)))
    source_features = [x for x in legacy if x["icgc_donor_id"] in positives]
    if {x["icgc_donor_id"] for x in source_features} != positives:
        raise ValueError("Positive cohort has missing ecDNA feature records")
    if len(source_features) != len({x["feature_id"] for x in source_features}):
        raise ValueError("Duplicate feature IDs in source")
    if any(x["classification"] != "ecDNA" or x["reference_version"] != "GRCh37" for x in source_features):
        raise ValueError("Non-ecDNA or non-GRCh37 feature encountered")

    if args.source_root:
        def copy_feature(row):
            source = args.source_root / row["feature_bed_file"]
            dest = raw / "feature_beds" / Path(row["feature_bed_file"]).name
            return snapshot(source, dest, "Exact GRCh37 ecDNA feature BED; 0-based half-open")
        with ThreadPoolExecutor(max_workers=8) as pool:
            manifest.extend(pool.map(copy_feature, source_features))
        write_csv(qc_dir / "enhancer_input_manifest.csv", manifest)
        print(f"Snapshotted {len(source_features)} ecDNA feature BEDs", flush=True)

    enhancer_index, enhancer_coordinates = load_enhancers(
        raw / "fantom5_hg19_permissive_enhancers.nochr.sorted.bed")
    donor_intervals, donor_features, feature_rows = defaultdict(list), defaultdict(list), []
    for row in source_features:
        donor, feature = row["icgc_donor_id"], row["feature_id"]
        bed = raw / "feature_beds" / Path(row["feature_bed_file"]).name
        original = intervals(bed)
        union = merge_intervals(original)
        length = sum(end - start for _, start, end in union)
        hits, covered = overlaps(union, enhancer_index)
        n = len(hits)
        result = {
            "id": donor, "feature_id": feature, "sample_name": row["sample_name"],
            "genome_build": "GRCh37/hg19", "bed_file": str(bed.relative_to(args.stage)),
            "feature_interval_n_raw": len(original), "feature_interval_n_merged": len(union),
            "feature_union_bp": length, "feature_enhancer_count": n,
            "feature_enhancer_density_per_mb": n * 1e6 / length,
            "feature_enhancer_covered_bp": covered,
            "legacy_total_bp": int(float(row["ecdna_total_bp"])),
            "legacy_enhancer_count": int(float(row["enhancer_count"])),
            "legacy_density_per_mb": float(row["enhancer_count_per_mb"]),
            "length_matches_legacy": int(length == int(float(row["ecdna_total_bp"]))),
            "count_matches_legacy": int(n == int(float(row["enhancer_count"]))),
        }
        feature_rows.append(result)
        donor_intervals[donor].extend(union)
        donor_features[donor].append(result)

    donor_rows, union_rows, hit_rows = [], [], []
    for person in cohort:
        donor = person["id"]
        is_positive = donor in positives
        union = merge_intervals(donor_intervals[donor])
        length = sum(end - start for _, start, end in union)
        hits, covered = overlaps(union, enhancer_index)
        feature_list = donor_features[donor]
        count = len(hits)
        density = count * 1e6 / length if is_positive else None
        feature_bp_sum = sum(x["feature_union_bp"] for x in feature_list)
        feature_count_sum = sum(x["feature_enhancer_count"] for x in feature_list)
        previous = master[donor]["enhancer_mapping_status"]
        donor_rows.append({
            "id": donor, "ecDNA_positive": int(is_positive),
            "direct_enhancer_annotation_status": "measured_union" if is_positive else "recorded_ecDNA_negative_structural_zero",
            "direct_enhancer_density_defined": int(is_positive),
            "direct_ecdna_feature_n": len(feature_list), "direct_ecdna_union_interval_n": len(union),
            "direct_ecdna_union_bp": length, "direct_ecdna_feature_bp_sum": feature_bp_sum,
            "direct_ecdna_bp_repeated_across_features": feature_bp_sum - length,
            "direct_enhancer_count": count, "direct_enhancer_feature_count_sum": feature_count_sum,
            "direct_enhancer_hits_repeated_across_features": feature_count_sum - count,
            "direct_enhancer_density_per_mb": density,
            "direct_enhancer_density_model_per_mb": density if is_positive else 0.0,
            "direct_enhancer_covered_bp": covered,
            "direct_enhancer_coverage_fraction": covered / length if is_positive else None,
            "log_direct_enhancer_density": math.log2(1 + density) if is_positive else 0.0,
            "log_direct_enhancer_count": math.log2(1 + count),
            "log_direct_ecdna_union_bp": math.log2(1 + length),
            "direct_enhancer_feature_max_density_per_mb": max((x["feature_enhancer_density_per_mb"] for x in feature_list), default=0.0),
            "previous_oncogene_window_mapping_status": previous,
            "previous_oncogene_window_missing_in_positive": int(is_positive and previous != "measured"),
            "previous_oncogene_symbols": master[donor]["Oncogenes"],
        })
        union_rows.extend({"id": donor, "chrom": chrom, "start0": start, "end0": end,
                           "length_bp": end - start} for chrom, start, end in union)
        for enhancer in sorted(hits):
            chrom, start, end = enhancer_coordinates[enhancer]
            hit_rows.append({"id": donor, "enhancer_id": enhancer, "chrom": chrom,
                             "enhancer_start0": start, "enhancer_end0": end})

    write_csv(processed / "enhancer_donor_features.csv", donor_rows)
    write_csv(processed / "enhancer_feature_annotations_long.csv", feature_rows)
    write_csv(processed / "enhancer_donor_union_intervals.csv", union_rows)
    write_csv(processed / "enhancer_donor_overlap_pairs.csv", hit_rows)
    missing_old = [x for x in donor_rows if x["previous_oncogene_window_missing_in_positive"]]
    write_csv(qc_dir / "enhancer_previous_missing_recovery.csv", missing_old)
    discrepancies = [x for x in feature_rows if not x["length_matches_legacy"] or not x["count_matches_legacy"]]
    write_csv(qc_dir / "enhancer_legacy_count_discrepancies.csv", discrepancies, list(feature_rows[0]))
    qc = {
        "cohort_n": len(cohort), "positive_n": len(positives), "negative_n": len(cohort) - len(positives),
        "positive_donors_mapped": sum(x["direct_enhancer_annotation_status"] == "measured_union" for x in donor_rows),
        "feature_beds_n": len(feature_rows), "enhancer_reference_unique_n": len(enhancer_coordinates),
        "recorded_negatives_with_source_ecDNA_features": len(negative_conflicts),
        "previous_missing_positive_n": len(missing_old),
        "previous_missing_positive_with_direct_enhancers": sum(x["direct_enhancer_count"] > 0 for x in missing_old),
        "previous_missing_positive_with_zero_direct_enhancers": sum(x["direct_enhancer_count"] == 0 for x in missing_old),
        "positive_with_zero_direct_enhancers": sum(x["ecDNA_positive"] and x["direct_enhancer_count"] == 0 for x in donor_rows),
        "donors_with_cross_feature_interval_overlap": sum(x["direct_ecdna_bp_repeated_across_features"] > 0 for x in donor_rows),
        "donors_with_repeated_enhancer_hits_across_features": sum(x["direct_enhancer_hits_repeated_across_features"] > 0 for x in donor_rows),
        "legacy_feature_count_mismatches": sum(not x["count_matches_legacy"] for x in feature_rows),
        "legacy_feature_length_mismatches": sum(not x["length_matches_legacy"] for x in feature_rows),
        "primary_feature": "log_direct_enhancer_density",
        "outcome_fields_used": [],
    }
    if qc["positive_donors_mapped"] != len(positives):
        raise ValueError("Incomplete positive donor annotation")
    qc_dir.mkdir(parents=True, exist_ok=True)
    (qc_dir / "enhancer_feature_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
