#!/usr/bin/env python3
"""Availability/identifier audit only. Does not inspect survival associations."""
import argparse
import csv
import re
import subprocess
from collections import Counter
from pathlib import Path


def read(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write(path, rows):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--project-root', type=Path, required=True)
    args = parser.parse_args()
    root, project = args.root.resolve(), args.project_root.resolve()
    out = root / 'results/resource_audit'; out.mkdir(parents=True, exist_ok=True)
    cohort = read(root / 'data/raw/gene/analysis_cohort.csv')
    cohort = [{'id': r['id'], 'histology': r['histology']} for r in cohort]
    ids = {r['id'] for r in cohort}
    master_path = root / 'data/raw/gene/pcawg_ecdna_master.csv'
    master = {r['icgc_donor_id']: r for r in read(master_path)}
    inventory = []

    def add(label, path, assembly, population, key, rows='', matched='', status='verified file', notes=''):
        inventory.append({'resource': label, 'exact_path': str(path), 'assembly': assembly,
                          'population_or_scope': population, 'join_key': key,
                          'source_rows': rows, 'current_656_donor_ID_matches': matched,
                          'verification_status': status, 'notes': notes})

    sources = [
        ('PCAWG donor clinical', 'pcawg_donor_clinical_August2016_v9', 'icgc_donor_id'),
        ('PCAWG stage and grade', 'pcawg_specimen_histology_August2016_v9_donor', 'icgc_specimen_id'),
        ('PCAWG purity ploidy WGD', 'consensus.20170217.purity.ploidy_donor', 'samplename')]
    for label, name, key in sources:
        path = project / 'Project_PCAWG/src_file' / name
        rows = read(path, '\t')
        matched = len(ids & {r[key] for r in rows})
        note = 'ID match does not imply every clinical field is available.'
        if key == 'icgc_specimen_id':
            note += ' Despite its retained header, this donor-centric file contains DO donor IDs.'
        add(label, path, 'Clinical table; not coordinate-bearing', 'PCAWG donors', key, len(rows), matched, notes=note)
    add('Frozen patient clinical fields', master_path, 'Clinical fields plus GRCh37 structural annotations',
        'Frozen six-histology cohort', 'icgc_donor_id', len(master), len(ids), notes='Coverage statistics use only clinical/purity fields; no outcomes analyzed.')

    missing = {'', 'na', 'nan', 'not available', 'not documented', 'not reported', 'unknown', 'not applicable'}
    variables = ['tumour_stage', 'tumour_grade', 'first_therapy_type', 'first_therapy_response',
                 'purity', 'ploidy', 'wgd_status', 'percentage_cellularity']
    coverage, values = [], []
    for variable in variables:
        for histology in ['ALL'] + sorted({r['histology'] for r in cohort}):
            subset = [r for r in cohort if histology == 'ALL' or r['histology'] == histology]
            entries = [master[r['id']][variable].strip() for r in subset]
            coverage.append({'variable': variable, 'histology': histology, 'cohort_n': len(subset),
                             'nonblank_n': sum(bool(v) for v in entries),
                             'nonblank_excluding_generic_unknown_n': sum(v.lower() not in missing for v in entries),
                             'interpretation': 'Text presence is not harmonized usability; inspect heterogeneous or unassessable labels.'})
        if variable in variables[:4]:
            for value, count in Counter(master[r['id']][variable] for r in cohort).most_common():
                values.append({'variable': variable, 'source_value': value, 'donor_n': count})

    manifest = project / 'Project_PCAWG/other_files/manifest/manifest-PCAWG-aaSuite_somatic_ss_specimen_id_added_07192023.csv'
    rows = read(manifest)
    add('PCAWG WGS sample/file crosswalk', manifest, 'Not coordinate-bearing', 'PCAWG WGS processing manifest',
        'patient_barcode to tm_specimen_id/tm_file_id', len(rows), len(ids & {r['patient_barcode'] for r in rows}),
        notes='WGS manifest, not an RNA-sequencing aliquot crosswalk; processing success is not proof of negative ecDNA status.')

    expression = project / 'Project_CCLE/essential_DepMap_files+expression_and_mutation_files+CRISPR_outcome_files/OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv'
    with expression.open() as handle:
        reader = csv.reader(handle); header = next(reader); index = header.index('ModelID')
        profiles = 0; models = set()
        for row in reader:
            profiles += 1; models.add(row[index])
    add('DepMap protein-coding RNA expression', expression, 'Not coordinate-bearing; upstream assembly not audited',
        'CCLE/DepMap cell lines, not PCAWG patients', 'ModelID (ACH namespace)', profiles, len(ids & models),
        notes=f'{len(models)} ModelIDs; {len(header)-6} gene columns. No direct patient-matched expression is supplied.')
    m05 = project / 'Project_Extension/02_ANALYSIS_MODULES/M05_ccle_transcriptional_efficiency/data/source'
    for label, name, key, note in [
        ('CCLE gene/Entrez dictionary', 'omics_gene_dictionary.csv', 'gene and entrez_id', 'Cross-layer gene names and Entrez IDs; not a complete HGNC historical-alias resolution resource.'),
        ('CCLE omics profile crosswalk', 'default_omics_profile_mapping.csv', 'ModelID and sequencing identifiers', 'CCLE model-to-assay link; cannot provide a PCAWG donor-to-RNA link.')]:
        rows = read(m05 / name)
        add(label, m05 / name, 'Not coordinate-bearing', 'CCLE/DepMap', key, len(rows), '', notes=note)

    pcawg = project / 'Project_PCAWG'
    add('GENCODE gene identifiers and coordinates', pcawg / 'Cosmic_CancerGeneCensus_Tsv_v104_GRCh37/gencode.v19.annotation.gff3',
        'GRCh37 / GENCODE v19', 'Reference annotation, not patient assays', 'gene_id, gene_name, chromosome, coordinates',
        notes='Supports stable-Ensembl-ID mapping; targeted rename audit already retained two direct bridges. No claim of exhaustive alias resolution.')
    add('COSMIC Cancer Gene Census', pcawg / 'Cosmic_CancerGeneCensus_Tsv_v104_GRCh37/Cosmic_CancerGeneCensus_v104_GRCh37.tsv',
        'GRCh37 / COSMIC v104', 'Reference gene set', 'GENE_SYMBOL; Ensembl identifiers embedded in SYNONYMS', 768,
        notes='Synonyms can collide with distinct valid symbols; do not apply blind alias replacement.')
    add('FANTOM5 permissive enhancers', pcawg / 'enhancer_mapping/fantom5_hg19_permissive_enhancers.nochr.sorted.bed',
        'hg19', 'Generic reference atlas, not patient-matched', 'Genomic coordinates', 65423,
        notes='Reference count verified by current direct-enhancer audit; not tumor H3K27ac or accessibility.')
    retain = project / 'Project_Extension/02_ANALYSIS_MODULES/M02_pcawg_retention_potential/data/source/total_REs_unique_hg19.csv'
    add('Retain-seq retention-element reference', retain, 'hg19, as named and documented in prior module',
        'Experimental cell-line reference, not PCAWG-matched', 'Genomic coordinates',
        status='File presence and prior module documentation checked; not independently re-counted',
        notes='Prior module documents three cell-line screens; interval overlap is transferable sequence annotation, not a tumor-specific chromatin measurement.')

    paths = subprocess.check_output(['rg', '--files', str(project)], text=True).splitlines()
    pattern = re.compile(r'expression|rnaseq|rna[_-]?seq|tpm|fpkm|rpkm|h3k27|atac|dnase|accessib|narrowpeak|broadpeak|\.bigwig$|\.bw$', re.I)
    found = [p for p in paths if pattern.search(p)]
    (out / 'targeted_filename_candidates.txt').write_text('\n'.join(found) + '\n')
    for label in ['Patient-matched PCAWG RNA matrix', 'Patient-matched PCAWG H3K27ac or accessibility']:
        add(label, project, 'Not established', 'Required same-patient/same-tumor assay', 'Donor/specimen/aliquot crosswalk required',
            status='Not located in bounded filename/document audit; absence not proved',
            notes='Search scope and candidates saved. No raw-file content scan of every archive or large download was performed.')
    write(out / 'inventory.csv', inventory)
    write(out / 'clinical_field_coverage.csv', coverage)
    write(out / 'clinical_raw_value_counts.csv', values)
    print(f'Saved {len(inventory)} resource inventory rows and {len(coverage)} coverage records; no model data changed.')


if __name__ == '__main__':
    main()
