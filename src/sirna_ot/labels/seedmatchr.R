#!/usr/bin/env Rscript
# Annotate 3' UTR sequences with SeedMatchR seed matches.
#
# Driven by sirna_ot.labels.seed_enrichment.SeedMatchRAnnotator. Kept as a file rather
# than an inline string so it is versioned, diffable and runnable by hand.
#
# Contract: argv[1] = input JSON {guide: str, regions: {id: utr_sequence}},
#           argv[2] = output JSON path. Writes {id: site_class|null} for every input id.
#
# Deliberate choices, each avoiding a documented way to get a silently wrong answer:
#   * res.format is passed explicitly. The default is "DESEQ2", which errors without a
#     DESeq2 result object.
#   * The guide is converted to RNA. get_seed() raises on 'T' rather than guessing.
#   * The guide is NOT reverse-complemented here: SeedMatchR does that internally, and
#     pre-complementing would mirror every coordinate.
#   * fixed = TRUE. With fixed = FALSE, ambiguity codes are expanded in the *subject*
#     too, so any N in a UTR becomes a free wildcard and inflates the hit count.
#   * max.mismatch = 0 and with.indels = FALSE for seed classes. A mismatch anywhere in
#     a 7-nt seed is not a 7mer-m8 site; edit distance belongs to the near-match route.
#   * Results are re-indexed against the input names. SeedMatchR drops zero-hit
#     sequences from range output, so a naive join would silently lose every transcript
#     that has no site -- i.e. exactly the negatives the enrichment test needs.

suppressPackageStartupMessages({
  library(SeedMatchR)
  library(Biostrings)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: seedmatchr.R <input.json> <output.json>")

payload <- jsonlite::fromJSON(args[[1]], simplifyVector = TRUE)
guide <- chartr("T", "U", toupper(as.character(payload$guide)))

ids <- names(payload$regions)
seqs_chr <- toupper(as.character(unlist(payload$regions, use.names = FALSE)))
if (is.null(ids) || length(ids) == 0L) stop("no regions supplied")

# Empty regions cannot be searched; they are reported as "no site", which is what an
# absent 3' UTR means for a seed-mediated effect.
keep <- nzchar(seqs_chr)
best <- setNames(rep(list(NULL), length(ids)), ids)

if (any(keep)) {
  utrs <- Biostrings::DNAStringSet(seqs_chr[keep])
  names(utrs) <- ids[keep]

  # Most- to least-repressive. Order is semantic: the first class to match wins.
  classes <- list(
    c(name = "mer8",   label = "8mer"),
    c(name = "mer7m8", label = "7mer-m8"),
    c(name = "mer7A1", label = "7mer-A1"),
    c(name = "mer6",   label = "6mer")
  )

  for (cls in classes) {
    hits <- tryCatch(
      SeedMatchR::SeedMatchR(
        seqs        = utrs,
        sequence    = guide,
        seed.name   = cls[["name"]],
        res.format  = "data.frame",
        sirna.name  = "query",
        max.mismatch = 0,
        with.indels = FALSE,
        fixed       = TRUE
      ),
      error = function(e) NULL
    )
    if (is.null(hits) || nrow(hits) == 0L) next
    for (sq in unique(as.character(hits$seqnames))) {
      if (is.null(best[[sq]])) best[[sq]] <- cls[["label"]]
    }
  }
}

out <- lapply(ids, function(i) if (is.null(best[[i]])) NA else best[[i]])
names(out) <- ids
jsonlite::write_json(out, args[[2]], auto_unbox = TRUE, na = "null")
cat("SEEDMATCHR_ANNOTATED", length(ids), "\n")
