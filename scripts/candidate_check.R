suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(survey)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# Directories
downloads_dir <- Sys.getenv("DOWNLOADS_DIR", unset = "~/Downloads/nhanes_2017_2018_xpt")
repo_dir <- Sys.getenv("REPO_DIR", unset = getwd())
log_dir <- file.path(repo_dir, "outputs", "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# Load data
read_xpt_local <- function(name) {
  path <- file.path(downloads_dir, name)
  if (!file.exists(path)) stop("Required XPT missing: ", path, call. = FALSE)
  haven::read_xpt(path)
}
DEMO <- read_xpt_local("DEMO_J.XPT")
BMX  <- read_xpt_local("BMX_J.XPT")
DXX  <- read_xpt_local("DXX_J.XPT")

# Get labels
dxx_labels <- vapply(DXX, function(x) attr(x, "label", exact = TRUE) %||% "", character(1))

# Candidate check
candidates <- "DXDTOPF" # Primary candidate
if (!("DXDTOPF" %in% names(DXX))) {
    candidates <- names(dxx_labels)[
        grepl("total", dxx_labels, ignore.case = TRUE) &
        grepl("percent", dxx_labels, ignore.case = TRUE) &
        grepl("fat", dxx_labels, ignore.case = TRUE)
    ]
}

audit_results <- list()

for (candidate_var in candidates) {
  message("Auditing candidate: ", candidate_var)

  # Prepare data
  analytic <- DEMO %>%
    select(SEQN, SDMVPSU, SDMVSTRA, WTMEC2YR, RIAGENDR, RIDAGEYR) %>%
    inner_join(BMX %>% select(SEQN, BMXBMI), by = "SEQN") %>%
    inner_join(DXX %>% select(SEQN, !!sym(candidate_var)), by = "SEQN") %>%
    rename(bodyfat_pct = !!sym(candidate_var)) %>%
    filter(
      RIDAGEYR >= 20, RIDAGEYR <= 59,
      !is.na(BMXBMI), !is.na(bodyfat_pct),
      !is.na(WTMEC2YR), !is.na(SDMVSTRA), !is.na(SDMVPSU),
      WTMEC2YR > 0
    )

  # Outlier handling
  initial_n <- nrow(analytic)
  analytic <- analytic %>%
    filter(bodyfat_pct >= 3, bodyfat_pct <= 65)
  outlier_n <- initial_n - nrow(analytic)

  analytic <- analytic %>%
    mutate(
      sex = factor(RIAGENDR, levels = c(1, 2), labels = c("Male", "Female")),
      BMIclass = cut(
        BMXBMI,
        breaks = c(-Inf, 18.5, 25, 30, 35, 40, Inf),
        labels = c("Under", "Normal", "Overweight", "Obesity I", "Obesity II", "Obesity III"),
        right = FALSE
      )
    )

  # Survey design
  nhanes_design <- svydesign(
    id = ~SDMVPSU,
    strata = ~SDMVSTRA,
    weights = ~WTMEC2YR,
    data = analytic,
    nest = TRUE
  )

  # Overall summaries by sex
  overall_summaries <- svyby(~bodyfat_pct, ~sex, nhanes_design, svyquantile,
                               quantiles = c(0.05, 0.25, 0.5, 0.75, 0.95), ci = FALSE, keep.var = FALSE)
  
  overall_summaries_df <- as.data.frame(overall_summaries)
  names(overall_summaries_df) <- c("sex", "q05", "q25", "q50", "q75", "q95")

  overall_summaries_df <- overall_summaries_df %>%
    rename(iqr_low = q25, median = q50, iqr_high = q75) %>%
    mutate(iqr = iqr_high - iqr_low, .keep="unused")

  # By BMI class x sex summaries
  class_means <- svyby(~bodyfat_pct, ~BMIclass + sex, nhanes_design, svymean, na.rm = TRUE)
  print(str(class_means))
  class_means_df <- as.data.frame(class_means) %>%
    rename(mean = bodyfat_pct) %>%
    mutate(
      `95_ci_low` = mean - 1.96 * se,
      `95_ci_high` = mean + 1.96 * se
    )

  # Sanity checks
  male_median <- overall_summaries_df$median[overall_summaries_df$sex == "Male"]
  female_median <- overall_summaries_df$median[overall_summaries_df$sex == "Female"]
  check1 <- male_median >= 18 && male_median <= 30
  check2 <- female_median >= 28 && female_median <= 42

  mean_normal_male <- class_means_df$mean[class_means_df$BMIclass == "Normal" & class_means_df$sex == "Male"]
  mean_ob3_male <- class_means_df$mean[class_means_df$BMIclass == "Obesity III" & class_means_df$sex == "Male"]
  diff_male <- mean_ob3_male - mean_normal_male

  mean_normal_female <- class_means_df$mean[class_means_df$BMIclass == "Normal" & class_means_df$sex == "Female"]
  mean_ob3_female <- class_means_df$mean[class_means_df$BMIclass == "Obesity III" & class_means_df$sex == "Female"]
  diff_female <- mean_ob3_female - mean_normal_female
  
  check3_male <- if(length(diff_male) > 0 && !is.na(diff_male)) diff_male >= 8 else FALSE
  check3_female <- if(length(diff_female) > 0 && !is.na(diff_female)) diff_female >= 8 else FALSE


  passes_all_checks <- check1 && check2 && check3_male && check3_female

  # Store results
  audit_results[[candidate_var]] <- list(
    candidate = candidate_var,
    label = dxx_labels[candidate_var],
    outliers_removed = outlier_n,
    overall_summaries = overall_summaries_df,
    class_means = class_means_df,
    checks = list(
      male_median_in_range = check1,
      female_median_in_range = check2,
      mean_diff_male_ok = check3_male,
      mean_diff_female_ok = check3_female
    ),
    passes_all = passes_all_checks
  )
}

# Format and write output
output_df <- bind_rows(lapply(audit_results, function(res) {
    overall <- res$overall_summaries %>%
        mutate(summary_type = "overall_by_sex") %>%
        select(summary_type, sex, everything())

    by_class <- res$class_means %>%
        mutate(summary_type = "mean_by_bmi_class_sex") %>%
        select(summary_type, BMIclass, sex, everything())

    checks <- as.data.frame(res$checks) %>%
        mutate(summary_type = "sanity_checks", BMIclass = NA, sex = NA)

    bind_rows(overall, by_class, checks) %>%
        mutate(candidate_variable = res$candidate, .before = 1)
}))

write_csv(output_df, file.path(log_dir, "dxx_candidate_audit.csv"))

# Print summary
passing_candidates <- names(audit_results)[sapply(audit_results, `[[`, "passes_all")]

if (length(passing_candidates) > 0) {
    chosen_candidate <- if ("DXDTOPF" %in% passing_candidates) "DXDTOPF" else passing_candidates[1]
    cat("Candidate check PASSED.\n")
    cat("Chosen variable:", chosen_candidate, "\n")
    cat("Label:", dxx_labels[chosen_candidate], "\n")
} else {
    cat("Candidate check FAILED. No variable passed all sanity checks.\n")
}

# Clean up temp script
# file.remove("scripts/candidate_check.R")
