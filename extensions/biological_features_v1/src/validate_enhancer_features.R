#!/usr/bin/env Rscript
# Independent data.table interval-join validation of the stdlib Python builder.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
root <- dirname(dirname(normalizePath(script)))
raw <- file.path(root, "data/raw/enhancer_inputs")
actual <- fread(file.path(root, "data/processed/enhancer_donor_features.csv"))
feature_meta <- fread(file.path(root, "data/processed/enhancer_feature_annotations_long.csv"))
segments <- rbindlist(lapply(seq_len(nrow(feature_meta)), function(i) {
  b <- fread(file.path(root, feature_meta$bed_file[i]), header = FALSE,
             col.names = c("chrom", "start", "end"))
  b[, `:=`(chrom = sub("^chr", "", as.character(chrom)), start = start + 1L,
           id = feature_meta$id[i])]
  b
}))
# Convert each 0-based half-open BED to 1-based inclusive before foverlaps.
setorder(segments, id, chrom, start, end)
segments[, block := cumsum(start > shift(as.numeric(cummax(end)), fill = -Inf) + 1),
         by = .(id, chrom)]
unions <- segments[, .(start = min(start), end = max(end)), by = .(id, chrom, block)]
enhancers <- fread(file.path(raw, "fantom5_hg19_permissive_enhancers.nochr.sorted.bed"),
                   header = FALSE, select = 1:4,
                   col.names = c("chrom", "start", "end", "enhancer_id"))
enhancers[, `:=`(chrom = sub("^chr", "", as.character(chrom)), start = start + 1L)]
setkey(enhancers, chrom, start, end)
hits <- foverlaps(unions, enhancers, by.x = c("chrom", "start", "end"),
                  by.y = c("chrom", "start", "end"), type = "any", nomatch = 0L)
counts <- hits[, .(independent_count = uniqueN(enhancer_id)), by = id]
lengths <- unions[, .(independent_bp = sum(end - start + 1)), by = id]
checks <- merge(actual[, .(id, ecDNA_positive, direct_enhancer_count,
                          direct_ecdna_union_bp, direct_enhancer_density_model_per_mb)],
                merge(counts, lengths, by = "id", all = TRUE), by = "id", all.x = TRUE)
checks[is.na(independent_count), independent_count := 0L]
checks[is.na(independent_bp), independent_bp := 0L]
checks[, independent_density := fifelse(independent_bp > 0,
                                        independent_count * 1e6 / independent_bp, 0)]
checks[, passed := direct_enhancer_count == independent_count &
                     direct_ecdna_union_bp == independent_bp &
                     abs(direct_enhancer_density_model_per_mb - independent_density) < 1e-8]
fwrite(checks, file.path(root, "results/feature_qc/enhancer_independent_R_validation.csv"))
stopifnot(nrow(checks) == nrow(actual), all(checks$passed))
cat("Independent R validation passed for", nrow(checks), "donors.\n")
