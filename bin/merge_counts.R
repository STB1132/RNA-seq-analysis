files <- list.files(
    ".",
    pattern = "\\.counts\\.txt$",
    recursive = TRUE,
    full.names = TRUE
)

cat("Files found:\n")
print(files)

if (length(files) == 0) {
    cat("Task directory contents:\n")
    print(list.files(".", recursive = TRUE, all.files = TRUE))
    stop("No featureCounts files found")
}

counts <- lapply(files, function(f) {

    x <- read.delim(
        f,
        comment.char = "#",
        check.names = FALSE
    )

    annotation_cols <- c(
        "Geneid", "Chr", "Start",
        "End", "Strand", "Length"
    )

    count_col <- setdiff(names(x), annotation_cols)

    if (length(count_col) != 1) {
        stop(paste("Unexpected count columns in:", f))
    }

    out <- x[, c("Geneid", count_col), drop = FALSE]

    sample_id <- sub(
        "\\\\.counts\\\\.txt$",
        "",
        basename(f)
    )

    names(out)[2] <- sample_id

    out
})

merged <- Reduce(
    function(x, y) merge(x, y, by = "Geneid", all = TRUE),
    counts
)

merged[is.na(merged)] <- 0

write.table(
    merged,
    "merged_counts.txt",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


