# Availability of resources for future feature development

This is a bounded local availability audit, not a new analysis protocol. It does not change the frozen M1–M5 predictors or examine survival associations. Exact paths, identifier coverage and verification limits are recorded in `results/resource_audit/inventory.csv`.

## Patient-matched data already available

The strongest immediately available additions are clinical and tumor-genome context, rather than a newly discovered functional assay. The original donor clinical and donor-centric histology files each contain 2,834 records and match all 656 current donor IDs. The histology table retains a column named `icgc_specimen_id`, but its values are actually donor-format `DO...` identifiers; this must be respected when joining.

| Resource in the frozen master | Coverage among 656 patients | Constraint before modeling |
|---|---:|---|
| Purity, ploidy and WGD | 640 for each | Sixteen missing records; define a common cohort or training-only missing-data procedure before comparing models |
| Stage text | 500 nonblank; 12 explicitly unknown | Mixed overall-stage, TNM and M-stage conventions; two further entries are `TxNxMx` |
| Grade text | 429 nonblank; 3 explicitly unknown | Includes unassessable and non-grade labels; requires histology-specific harmonization |
| First therapy type | 308 nonblank | Includes 126 explicitly recorded as no treatment; treatment timing is not established |
| First therapy response | 113 excluding unknown | Post-treatment information, unsuitable as an ordinary baseline predictor |
| Percentage cellularity | 269 nonblank | Sparse and histology-dependent; not interchangeable with computational tumor purity |

Stage is absent for all 31 glioblastoma patients. The nonblank, non-unknown stage counts are 80 medulloblastoma, 91 esophageal, 63 ovarian, 185 pancreatic and 69 melanoma patients. An M-stage label in medulloblastoma must not be silently equated to an overall stage in another cancer. Grade also has strongly uneven histology coverage. These fields cannot be made comparable by simply converting all strings to one ordinal scale.

Therapy type is populated only for esophageal, pancreatic and melanoma records. Treatment receipt and response can occur after the survival time origin, so including them without dates risks using future information and introducing treatment-selection or immortal-time bias. A temporal treatment model would require a different question and additional timing data.

The PCAWG processing manifest contains 2,908 rows for 2,785 donor identifiers; 654 of the 656 current IDs match. It links donor, tumor/normal specimen, file and repository identifiers. This is a useful **WGS crosswalk**, but is not evidence of an available RNA-sequencing aliquot or a matched chromatin assay.

## RNA expression: available locally, but for CCLE

The located full expression matrix is `OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv` under the CCLE DepMap input folder. Its contents were checked: 1,775 profiles, 1,719 distinct `ModelID` values and 19,215 protein-coding gene columns. The identifiers are cell-line `ACH...` IDs, not the PCAWG donor cohort. The associated default-profile crosswalk has 1,732 records. The gene dictionary contains 19,215 RNA-column records and 19,955 WGS-CN-column records with symbols and Entrez IDs.

These resources support matched expression/CN work in cell lines and were already used by the CCLE extension. They cannot supply patient-matched expression values for the 656 survival patients. Their upstream genome assembly was not independently audited here; the expression matrix itself is not coordinate-bearing.

No patient-matched PCAWG gene-expression matrix was located in the targeted filename and documentation search. This is not proof that none exists in an uninspected archive or outside the project. Before a patient transcriptional feature is feasible, obtain a gene-level expression matrix plus its normalization, gene-annotation release and donor–specimen–RNA-aliquot mapping. Then quantify overlap with the frozen 656 patients and verify that RNA and ecDNA measurements refer to the same tumor specimen or a scientifically justified match. Availability of WGS identifiers alone does not establish that match.

## Functional regulatory data and reference annotations

No actual patient-matched PCAWG H3K27ac, ATAC-seq or equivalent accessibility dataset was located. The existing FANTOM5 hg19 enhancer atlas is a generic reference. The local Retain-seq interval resource is documented as an experimental reference from three cell-line screens, not assays of these PCAWG tumors. Both can annotate tumor ecDNA coordinates, but neither measures enhancer activation or retention activity in an individual patient. Prior references to H3K27ac in reports describe biological motivation or future validation, not evidence that a matched assay file is present.

GENCODE v19 GRCh37 and COSMIC v104 GRCh37 are available for more careful identifier normalization. The separate annotation audit already identified two stable-ID-supported historical-symbol mismatches, plus additional locus-compatible candidates. A versioned HGNC/Ensembl/RefSeq crosswalk remains preferable to blind synonym expansion. The CCLE symbol/Entrez dictionary is useful metadata, but is not a complete historical gene-name resolution service.

## Practical next steps after the frozen analysis

1. Evaluate a prospectively specified purity/ploidy/WGD-adjusted comparison. These are already matched for 640 patients and could test whether ecDNA features add information beyond broader genomic context. This would be a new exploratory protocol, not a modification of the current run.
2. Harmonize stage and grade within histology, document which staging systems and dates are represented, and audit the resulting coverage before deciding whether a clinically richer comparison is defensible.
3. Resolve gene identifiers with stable IDs and explicit locus checks, retaining original symbols and an audit of every change. Do not replace frozen gene counts after seeing their performance.
4. Acquire and verify patient-matched PCAWG RNA data if transcriptional activity becomes the next question. Treat matched H3K27ac/accessibility as a separate data-acquisition requirement, not a feature already recoverable from reference enhancer density.

None of these options guarantees better prediction or a significant association. They address identifiable gaps in clinical adjustment, gene identity and biological measurement.

## Reproducibility and scope

The audit script is `src/audit_next_feature_resources.py`. Outputs include the exact-path inventory, clinical field coverage by histology, raw clinical-label counts and targeted filename candidates. Only availability, identifier matching and annotation metadata were examined. No model was fit, no outcome-based feature screening was performed, no new datasets were downloaded, and no frozen input was modified. The search was intentionally bounded rather than an exhaustive inspection of every project archive.
