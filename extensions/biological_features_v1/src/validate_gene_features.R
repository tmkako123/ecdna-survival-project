#!/usr/bin/env Rscript
# Independent base-R reconstruction of the Python-built gene features.
# Only donor IDs and recorded ecDNA CN are used from the cohort input.

args <- commandArgs(trailingOnly = TRUE)
root_arg <- match("--root", args)
if (!is.na(root_arg)) {
  root <- normalizePath(args[root_arg + 1L], mustWork = TRUE)
} else {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  script_path <- gsub("~+~", " ", sub("^--file=", "", script_arg[1L]), fixed = TRUE)
  root <- dirname(dirname(normalizePath(script_path, mustWork = TRUE)))
}
raw <- file.path(root, "data/raw/gene")
out <- file.path(root, "data/processed/gene_features")
cohort <- read.csv(file.path(raw, "analysis_cohort.csv"), stringsAsFactors = FALSE)
cohort <- cohort[, c("id", "raw_cn")]
x <- read.csv(file.path(out, "gene_features_by_donor.csv"), stringsAsFactors = FALSE)
g <- read.delim(file.path(raw, "69c7636c40f4f4420b9f6cd6_gene_list.tsv"),
                stringsAsFactors = FALSE, check.names = FALSE, quote = "", na.strings = character())
a <- read.csv(file.path(raw, "aggregated_results_ecDNA_only.csv"),
              stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())
cgc <- read.delim(file.path(raw, "Cosmic_CancerGeneCensus_v104_GRCh37.tsv"),
                  stringsAsFactors = FALSE, check.names = FALSE, quote = "", na.strings = character())
a$id <- sub("-.*$", "", a[["Sample name"]])
a <- a[a$id %in% cohort$id & a$Classification == "ecDNA", ]
g$feature_id <- paste(g$sample_name, g$amplicon_number, g$feature, sep = "_")
g <- g[g$feature_id %in% a[["Feature ID"]], ]
g$id <- sub("-.*$", "", g$sample_name)
g$gene_cn <- as.numeric(g$gene_cn)
onc <- cgc$GENE_SYMBOL[grepl("oncogene", cgc$ROLE_IN_CANCER, ignore.case = TRUE)]
t1 <- cgc$GENE_SYMBOL[grepl("oncogene", cgc$ROLE_IN_CANCER, ignore.case = TRUE) & cgc$TIER == 1]

checks <- data.frame(check = character(), passed = logical(), stringsAsFactors = FALSE)
check <- function(value, label) {
  checks <<- rbind(checks, data.frame(check = label, passed = isTRUE(value)))
}
same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = 1e-12))
check(nrow(x) == 656 && nrow(cohort) == 656, "656 frozen-cohort donors")
check(!anyDuplicated(x$id) && setequal(x$id, cohort$id), "Unique and unchanged donor IDs")
x <- x[match(cohort$id, x$id), ]
check(sum(x$recorded_ecdna_positive) == 148, "148 recorded ecDNA-positive donors")
check(all(x$recorded_ecdna_positive == (cohort$raw_cn > 0)), "Recorded status matches frozen CN definition")
check(nrow(a) == 241 && !anyDuplicated(a[["Feature ID"]]), "241 unique source ecDNA features")
check(nrow(g) == 4208 && !anyDuplicated(paste(g$feature_id, g$gene)), "4208 unique source feature-gene records")
check(!anyNA(x), "No missing derived values in this fully annotated cohort")
check(all(is.finite(as.numeric(g$gene_cn))) && all(as.numeric(g$gene_cn) > 0), "All gene CN values finite and positive")
check(sum(a[["All genes"]] == "[]") == 15, "15 explicit no-gene features")
check(sum(a$Oncogenes == "[]") == 91, "91 explicit no-source-oncogene features")
check(sum(x$all_genes_n[x$recorded_ecdna_positive == 1] == 0) == 2, "Two positive donors explicitly carry no annotated genes")

sets <- list(all_genes = unique(g$gene), source_oncogene = unique(g$gene[g$is_canonical_oncogene == "True"]),
             cgc_gene = cgc$GENE_SYMBOL, cgc_oncogene = onc, cgc_tier1_oncogene = t1)
for (prefix in names(sets)) {
  z <- g[g$gene %in% sets[[prefix]], ]
  if (prefix == "source_oncogene") z <- z[z$is_canonical_oncogene == "True", ]
  # Reconstruct a unique donor-gene table directly from the original gene file.
  u <- aggregate(gene_cn ~ id + gene, data = z, FUN = max)
  n <- table(u$id)
  expected_n <- as.numeric(n[match(x$id, names(n))]); expected_n[is.na(expected_n)] <- 0
  check(same(x[[paste0(prefix, "_n")]], expected_n), paste(prefix, "union count from raw gene table"))
  check(same(x[[paste0("log2p1_", prefix, "_n")]], log2(1 + expected_n)), paste(prefix, "log2(1+count) transform"))
  if (grepl("oncogene", prefix, fixed = TRUE)) {
    for (stat in c("sum", "max")) {
      v <- aggregate(gene_cn ~ id, data = u, FUN = get(stat))
      expected <- v$gene_cn[match(x$id, v$id)]; expected[is.na(expected)] <- 0
      check(same(x[[paste0(prefix, "_cn_", stat)]], expected), paste(prefix, "per-gene-max CN", stat))
    }
  }
}
count_cols <- grep("_n$|_cn_sum$|_cn_max$", names(x), value = TRUE)
check(all(as.matrix(x[x$recorded_ecdna_positive == 0, count_cols]) == 0), "Recorded negatives retain structural zero features")
check(all(x$gene_annotations_complete == 1 & x$source_oncogene_annotations_complete == 1),
      "Every positive source annotation complete; no missing-to-zero substitution")

destination <- file.path(root, "results/qc")
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
write.csv(checks, file.path(destination, "gene_feature_validation.csv"), row.names = FALSE)
print(checks, row.names = FALSE)
if (!all(checks$passed)) stop("Gene-feature independent validation failed")
cat("All", nrow(checks), "independent gene-feature checks passed.\n")
