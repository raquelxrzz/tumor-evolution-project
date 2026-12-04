
# Merge mutations across all samples for DPClust
# Missing mutations are added as zero-count rows.

input_dir <- "inst/extdata/our_data/Data"
output_dir <- "inst/extdata/our_data/Data_union"

# Find input files
files <- sort(list.files(
  input_dir,
  pattern = "^ICGC_PCA035_T[0-9]+_dp_input\\.txt$",
  full.names = TRUE
))

if (length(files) < 2) {
  stop("Could not find at least two input files.")
}

# Read all files
data <- lapply(files, read.table,
               header = TRUE,
               stringsAsFactors = FALSE,
               check.names = FALSE)

# Required columns
required <- c(
  "chr", "end", "WT.count", "mut.count",
  "subclonal.CN", "mutation.copy.number",
  "subclonal.fraction", "no.chrs.bearing.mut", "phase"
)

for (i in seq_along(data)) {
  missing_cols <- setdiff(required, names(data[[i]]))
  if (length(missing_cols) > 0) {
    stop("Missing columns in ", basename(files[i]), ": ",
         paste(missing_cols, collapse = ", "))
  }
}

# Create mutation identifiers
keys <- lapply(data, function(d) {
  paste(d$chr, d$end, sep = ":")
})

# Check duplicates
for (i in seq_along(keys)) {
  if (anyDuplicated(keys[[i]])) {
    stop("Duplicated chr + end mutations in: ", basename(files[i]))
  }
}

# Create union of all mutations
all_mutations <- unique(unlist(keys, use.names = FALSE))

cat("Total mutations in union:", length(all_mutations), "\n")

# Create output directory
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Process each sample
for (i in seq_along(data)) {

  d <- data[[i]]
  idx <- match(all_mutations, keys[[i]])

  # Identify mutations missing from this sample
  missing <- is.na(idx)

  # Create output table with same columns and types
  result <- d[rep(1, length(all_mutations)), , drop = FALSE]

  # Set common mutation coordinates
  split_keys <- strsplit(all_mutations, ":", fixed = TRUE)

  result$chr <- vapply(split_keys, `[`, character(1), 1)
  result$end <- as.numeric(vapply(split_keys, `[`, character(1), 2))

  # Copy original rows where mutations are present
  present <- which(!missing)
  result[present, ] <- d[idx[present], ]

  # Fill missing mutations
  absent <- which(missing)

  if (length(absent) > 0) {

    # No reads assigned to the missing mutation
    result$WT.count[absent] <- 0
    result$mut.count[absent] <- 0

    # Mutation-specific values
    result$mutation.copy.number[absent] <- 0
    result$subclonal.fraction[absent] <- 0

    # Use chromosome-specific median copy number
    for (j in absent) {
      chr_rows <- which(as.character(d$chr) == as.character(result$chr[j]))

      if (length(chr_rows) > 0) {
        result$subclonal.CN[j] <-
          median(d$subclonal.CN[chr_rows], na.rm = TRUE)
      } else {
        result$subclonal.CN[j] <-
          median(d$subclonal.CN, na.rm = TRUE)
      }
    }

    result$no.chrs.bearing.mut[absent] <- 1
    result$phase[absent] <- "unphased"
  }

  # Save output
  output_file <- file.path(output_dir, basename(files[i]))

  write.table(
    result,
    output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )

  cat(
    basename(files[i]),
    ": original =", nrow(d),
    "| added =", length(absent),
    "| final =", nrow(result), "\n"
  )
}

cat("\nAll samples processed.\n")
cat("Total mutations per sample:", length(all_mutations), "\n")
cat("Output directory:", output_dir, "\n")

