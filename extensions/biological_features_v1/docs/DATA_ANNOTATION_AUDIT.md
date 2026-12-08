# Biological annotation audit

This document describes the gene-cargo and reference-enhancer features added to the frozen PCAWG analysis cohort. It reports annotation coverage, definitions and reproducibility checks. It does not report model performance or survival associations.

## Cohort and source assembly

The original 656-patient, six-histology cohort is retained: 148 patients have recorded ecDNA copy number greater than zero and 508 have recorded zero. No patient is removed because the new biological annotations are unavailable. These remain the previously selected patients, not a new or representative all-PCAWG cohort.

Gene sources are packaged in `data/raw/gene/`. They comprise the frozen cohort and master tables, ecDNA-classified aggregate records, the original detailed gene-CN table, and COSMIC Cancer Gene Census v104 GRCh37. The donor identifier is the sample-name prefix before the first hyphen. Detailed gene records join to aggregate features using `sample_name + "_" + amplicon_number + "_" + feature`. Every recorded-positive donor matches source ecDNA features, and each contributes one tumor sample.

Enhancer sources are packaged in `data/raw/enhancer_inputs/`: the hg19 FANTOM5 permissive enhancer reference, the previous exact-feature overlap manifest, the frozen cohort/master, and 241 original ecDNA interval BED files. The reference contains 65,423 unique enhancer intervals. The ecDNA coordinates are GRCh37; hg19 and GRCh37 resources are used consistently. GRCh38 CCLE annotations are not mixed into this analysis.

The builder-generated inventories record source locations and SHA256 checksums. `source_copy_inventory_original.json` retains the original gene-source locations; the current inventory records the packaged copies. All five gene-source copies match their original checksums. Both builders can reproduce the primary annotations from the packaged inputs.

## Gene cargo: what was calculated

For each patient, source gene annotations are combined across all ecDNA features and deduplicated by gene symbol. The primary cargo feature counts exact matches to the fixed COSMIC oncogene set: 328 Tier 1/2 genes whose `ROLE_IN_CANCER` contains `oncogene`. The Tier-1-only subset contains 287 genes. The modeled variable is `log2(1 + cgc_oncogene_n)`, exposed as `log_cgc_oncogenes` in the assembled modeling table.

The original source's canonical-oncogene list is a different, broader annotation. Its counts are retained as `source_oncogene_n`, but are not relabeled as COSMIC counts. All annotated genes and all CGC genes, regardless of role, are also summarized descriptively.

Detailed records supply actual gene-level CN. For each donor and gene, the builder first takes the maximum gene CN across ecDNA features, then calculates a sum or maximum across the relevant fixed gene set. This prevents repeated copies of the same gene annotation from being counted twice across reconstructed features. The sum is a **copy-dosage index**, not a measurement of gene expression, total physical ecDNA abundance or functional dependence. Gene-CN summaries are retained for inspection; the frozen primary cargo model uses gene count.

| Gene annotation check | Result |
|---|---:|
| Positive donors matched to source features | 148/148 |
| Distinct ecDNA features | 241 |
| Gene-feature records | 4,208 |
| Features with at least one annotated gene | 226 |
| Donors with at least one annotated gene | 146 |
| Explicit empty all-gene feature lists | 15 |
| Explicit empty source-oncogene feature lists | 91 |
| Positive donors with no source-annotated oncogene | 33 |
| Positive donors with no exact-symbol CGC oncogene | 60 |
| Positive donors with genuinely missing gene-list annotations | 0 |

The detailed gene table exactly reproduces the aggregate all-gene and source-oncogene lists. Donor unions exactly reproduce the frozen master's gene strings. The original master had converted explicit empty lists to missing-looking strings; examining the source lists establishes which cases are known annotation zeros. These cases must not be mistaken for absent data.

The independent R validator reconstructs counts, transformations and gene-CN summaries directly from the packaged original gene table. All 29 checks pass. The audit is saved in `results/qc/gene_feature_validation.csv` and can be rerun with `Rscript src/validate_gene_features.R`.

### Gene identity and functional limits

Exact symbol matching is transparent but incomplete when annotation versions use different names. Unverified COSMIC synonym expansion is not safe: its synonym lists include GRIP1 for NCOA2 and POLH for POLQ, although GRIP1 and POLH also identify distinct genes at different loci. These suggestions are retained for audit only; no synonym mapping is applied.

A separate, outcome-blind audit inspected five historical-symbol candidates present in eight different patients. All eight associated ecDNA features overlap the proposed modern CGC gene locus. Two mappings additionally have a direct stable-Ensembl-ID bridge between local GENCODE v19 and CGC; the other three remain candidate mappings in this audit.

| Source symbol | Candidate CGC symbol | Donors carrying source symbol | Evidence retained |
|---|---|---:|---|
| MYCL1 | MYCL | 3 | Candidate locus overlaps; no direct old-symbol stable-ID bridge established here |
| MYST3 | KAT6A | 2 | Candidate locus overlaps; no direct old-symbol stable-ID bridge established here |
| MKL1 | MRTFA | 1 | Shared ENSG00000196588; matching GRCh37 gene interval |
| WHSC1L1 | NSD3 | 1 | Shared ENSG00000147548; matching GRCh37 gene interval |
| MLL2 | KMT2D | 1 | Candidate locus overlap; requires identifier confirmation rather than name alone |

Thus, two donor annotations have directly verified stable-ID evidence for undercoverage by strict symbols, while six additional donors carry locus-compatible candidates. This targeted audit is not an exhaustive estimate of missed genes. No mappings, count corrections or alternative model fits were introduced after the feature specification was frozen. The detailed evidence and a verbatim GENCODE gene-row subset are saved under `results/feature_qc/gene_symbol_rename_*`.

Annotated genes can also be truncated. The original truncation flag is preserved in the gene-feature long table, but truncated genes are not excluded from the count. For example, the MKL1-bearing feature overlaps approximately 37% of the CGC MRTFA gene span. Neither an annotation overlap nor membership in an oncogene set establishes an intact, expressed or biologically active oncogene in that patient's tumor. An oncogene role can also depend on tissue and alteration mechanism; amplification of every listed gene is not assumed to be oncogenic.

## Enhancers: direct ecDNA overlap

The new enhancer feature measures **reference enhancer density directly on reconstructed ecDNA segments**. It does not reuse the earlier neighborhoods around ecDNA-carried oncogene bodies.

BED coordinates remain zero-based and half-open. Intervals are merged within donor and chromosome. A reference enhancer must overlap by at least one base; touching boundaries alone does not count. Each enhancer identifier is counted once per donor, even if it overlaps multiple segments. The primary density is:

\[
D_i = \frac{10^6\,N_i}{L_i},
\qquad X_i = \log_2(1+D_i),
\]

where \(N_i\) is the number of distinct overlapping reference enhancers and \(L_i\) is the union length of reconstructed ecDNA genomic intervals in base pairs. Union length is not copy-number weighted and is not necessarily the length of a physical circular molecule.

All 148 positive donors have valid direct annotations. The newly calculated feature lengths and enhancer counts agree with the previous exact-feature reference for all 241 features. No cross-feature interval overlap or repeated enhancer hit was observed in this cohort; deduplication nevertheless remains explicit in the algorithm.

The earlier oncogene-window master lacked annotation for 35 positive patients. Of these, 33 had no source-annotated oncogene; the remaining two carried MYST3 or MYCL1 labels. The direct interval method does not require an oncogene match, so it provides measurements for all 35: **33 have overlapping reference enhancers and two have a measured zero**. These two are the only positive donors without a direct reference-enhancer overlap.

This is an improvement in annotation completeness, not recovery of previously missing functional enhancer assays. The old features counted neighborhoods around oncogene bodies at several flank widths, including sequence outside ecDNA. The new feature answers a different spatial question by restricting overlap to reconstructed ecDNA intervals. Values from the two definitions should not be treated as interchangeable measurements.

FANTOM5 is a reference atlas. These features do not measure tumor-specific enhancer activity, H3K27ac, enhancer–gene contacts, transcription, BET occupancy or chromosome hitchhiking. Coordinate overlap supports a structural annotation, not a causal regulatory mechanism.

## Missingness, negative calls and future normalization

Explicit empty positive annotations yield measured zero counts. Missing or invalid positive intervals stop validation; missing gene annotations are preserved rather than silently zero-filled. All current positive inputs pass completeness checks. Recorded-negative donors receive structural-zero gene counts. Their physical enhancer density is undefined and is left blank in its descriptive field; a separate model feature is encoded zero, with an explicit density-defined flag. CN remains present in expanded models.

The original negative-call ascertainment caveat is unchanged. Annotation reconstruction does not independently prove a negative ecDNA call or adequate assay sensitivity in every recorded-negative patient.

Future gene-identity normalization should use a versioned HGNC/Ensembl/RefSeq crosswalk, preserve original symbols and transcript identifiers, prioritize stable IDs over aliases, confirm GRCh37 locus agreement, and reject ambiguous or conflicting mappings. All candidate changes should have a row-level audit and independent validation. Any normalized feature model belongs in a new, explicitly exploratory protocol version; it must not silently replace the currently frozen model inputs.

## Principal files

- `data/processed/gene_features/gene_features_by_donor.csv`: donor gene counts and dosage summaries.
- `data/processed/gene_features/ecdna_gene_feature_long.csv`: feature-level genes, CN, truncation and CGC flags.
- `data/processed/gene_features/gene_symbol_match_audit.csv`: exact matches and unapplied synonym suggestions.
- `data/processed/gene_features/gene_feature_qc.json`: coverage and reconciliation checks.
- `data/processed/enhancer_donor_features.csv`: direct enhancer measurements and zero/undefined flags.
- `data/processed/enhancer_donor_union_intervals.csv` and `enhancer_donor_overlap_pairs.csv`: auditable interval unions and enhancer matches.
- `results/feature_qc/enhancer_feature_qc.json` and `enhancer_previous_missing_recovery.csv`: enhancer coverage and the 35 recovered direct annotations.
- `results/feature_qc/gene_symbol_rename_candidate_audit.csv`: targeted rename evidence, without changing primary annotations.
- `config/enhancer_feature_definitions.json` and `docs/PROTOCOL.md`: frozen feature definitions and modeling scope.
