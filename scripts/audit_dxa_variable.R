suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(readr)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

downloads_dir <- Sys.getenv("DOWNLOADS_DIR", unset = "~/Downloads/nhanes_2017_2018_xpt")
repo_dir <- Sys.getenv("REPO_DIR", unset = getwd())
log_dir <- file.path(repo_dir, "outputs", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# Load DXX_J.XPT
dxx_path <- file.path(downloads_dir, "DXX_J.XPT")
if (!file.exists(dxx_path)) {
  stop("DXX_J.XPT not found at: ", dxx_path)
}
DXX <- haven::read_xpt(dxx_path)

# Create and save the variable dictionary
dxx_labels_df <- tibble(
  variable = names(DXX),
  label = vapply(DXX, function(x) attr(x, "label", exact = TRUE) %||% "", character(1))
)
write_tsv(dxx_labels_df, file.path(log_dir, "dxx_j_variables.tsv"))

# Replicate the fuzzy search to find the plotted variable
dxx_labels <- setNames(dxx_labels_df$label, dxx_labels_df$variable)
candidates <- names(dxx_labels)[grepl("percent\\s*fat|%\\s*fat|whole\\s*body", dxx_labels, ignore.case = TRUE)]
pct_var <- if (length(candidates) > 0) candidates[1] else NA_character_

# Print the resolved variable and its label
if (!is.na(pct_var)) {
  cat("Resolved DXA variable currently used in analysis:\n")
  cat("Name:", pct_var, "\n")
  cat("Label:", dxx_labels[pct_var], "\n")
} else {
  cat("Could not resolve the DXA variable using the current logic.\n")
}
