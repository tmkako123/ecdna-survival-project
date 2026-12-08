#!/usr/bin/env python3
"""Read-only annotation audit. Never modifies frozen features or model inputs.

Five historically named candidate symbols are inspected without applying any
mapping. A GENCODE stable-ID bridge is stronger evidence than locus overlap;
locus compatibility alone is not treated as an identity confirmation.
"""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path


def table(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--gencode', type=Path, required=True,
                        help='Existing local GENCODE v19 GFF3; only matching gene rows are retained as audit evidence.')
    args = parser.parse_args()
    root = args.root.resolve()
    candidates = {'MYCL1': 'MYCL', 'MYST3': 'KAT6A', 'MKL1': 'MRTFA',
                  'WHSC1L1': 'NSD3', 'MLL2': 'KMT2D'}
    cgc_path = root / 'data/raw/gene/Cosmic_CancerGeneCensus_v104_GRCh37.tsv'
    genes_path = root / 'data/processed/gene_features/ecdna_gene_feature_long.csv'
    cgc = {r['GENE_SYMBOL']: r for r in table(cgc_path, '\t')}
    genes = table(genes_path)
    ensembl_to_cgc = {e: symbol for symbol, row in cgc.items()
                      for e in re.findall(r'ENSG\d+', row['SYNONYMS'])}
    bridges = {}
    evidence_lines = []
    digest = hashlib.sha256()
    with args.gencode.open('rb') as handle:
        for raw_line in handle:
            digest.update(raw_line)
            if raw_line.startswith(b'#'):
                continue
            fields = raw_line.decode('utf-8').rstrip().split('\t')
            if len(fields) != 9 or fields[2] != 'gene':
                continue
            attr = dict(p.split('=', 1) for p in fields[8].split(';') if '=' in p)
            source = attr.get('gene_name')
            ensembl = attr.get('gene_id', '').split('.')[0]
            if source in candidates and ensembl_to_cgc.get(ensembl) == candidates[source]:
                bridges[source] = ensembl
                evidence_lines.append(raw_line.decode('utf-8'))

    audit = []
    for row in genes:
        source = row['gene_symbol']
        if source not in candidates:
            continue
        target = candidates[source]
        cg = cgc[target]
        start, end = int(cg['GENOME_START']) - 1, int(cg['GENOME_STOP'])
        intervals = []
        bed = root / 'data/raw/enhancer_inputs/feature_beds' / (row['feature_id'] + '_intervals.bed')
        with bed.open() as handle:
            for line in handle:
                if line.startswith('#') or not line.strip():
                    continue
                fields = line.split()
                if fields[0].removeprefix('chr') == cg['CHROMOSOME']:
                    lo, hi = max(start, int(fields[1])), min(end, int(fields[2]))
                    if hi > lo:
                        intervals.append((lo, hi))
        merged = []
        for lo, hi in sorted(intervals):
            if merged and lo <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], hi)
            else:
                merged.append([lo, hi])
        overlap = sum(hi - lo for lo, hi in merged)
        audit.append({
            'id': row['id'], 'source_symbol': source, 'candidate_CGC_symbol': target,
            'feature_id': row['feature_id'], 'source_transcript_identifier': row['source_transcript_identifier'],
            'source_truncated_flag': row['truncated'],
            'stable_ensembl_bridge': bridges.get(source, ''),
            'evidence_class': 'GENCODE_CGC_stable_ID_bridge_and_locus_overlap' if source in bridges and overlap else
                              'candidate_locus_compatible_only' if overlap else 'candidate_locus_not_supported',
            'CGC_chromosome': cg['CHROMOSOME'], 'CGC_gene_start_1based': cg['GENOME_START'],
            'CGC_gene_end_1based': cg['GENOME_STOP'], 'ecDNA_gene_overlap_bp': overlap,
            'CGC_gene_span_bp': end - start, 'ecDNA_gene_overlap_fraction': overlap / (end - start),
            'mapping_applied_to_frozen_features': 0,
        })
    out = root / 'results/feature_qc'
    out.mkdir(parents=True, exist_ok=True)
    with (out / 'gene_symbol_rename_candidate_audit.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(audit[0]))
        writer.writeheader()
        writer.writerows(audit)
    (out / 'gene_symbol_rename_gencode_evidence.gff3').write_text(''.join(evidence_lines))
    summary = {
        'candidate_symbol_n': len({r['source_symbol'] for r in audit}),
        'candidate_donor_n': len({r['id'] for r in audit}),
        'stable_ID_supported_symbol_n': len(bridges),
        'stable_ID_supported_donor_n': len({r['id'] for r in audit if r['stable_ensembl_bridge']}),
        'candidate_locus_compatible_records': sum(r['ecDNA_gene_overlap_bp'] > 0 for r in audit),
        'mappings_applied': 0,
        'interpretation': 'Targeted, non-exhaustive audit; candidate locus compatibility is not identity proof. No numerical correction or outcome analysis is performed.',
        'gencode_original_path': str(args.gencode.resolve()),
        'gencode_sha256': digest.hexdigest(),
        'CGC_input_path': str(cgc_path),
        'source_gene_input_path': str(genes_path),
        'evidence_subset': 'gene_symbol_rename_gencode_evidence.gff3 contains the verbatim matching GENCODE gene rows.',
    }
    (out / 'gene_symbol_rename_audit_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
