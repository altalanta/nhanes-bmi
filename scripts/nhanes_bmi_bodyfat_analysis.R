suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(forcats)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# Directories -------------------------------------------------------------
downloads_dir <- Sys.getenv("DOWNLOADS_DIR", unset = "~/Downloads/nhanes_2017_2018_xpt")
repo_dir <- Sys.getenv("REPO_DIR", unset = getwd())
out_dir <- file.path(repo_dir, "outputs")
fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
log_dir <- file.path(out_dir, "logs")
reports_dir <- file.path(repo_dir, "reports")

for (path in c(fig_dir, tab_dir, log_dir, reports_dir)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

log_file <- file.path(log_dir, "analysis_log.txt")
log_msg <- function(...) {
  cat(paste0(format(Sys.time(), "%F %T"), " | ", paste0(..., collapse = " "), "\n"),
      file = log_file, append = TRUE)
}

# Data ingestion ----------------------------------------------------------
read_xpt_local <- function(name) {
  path <- file.path(downloads_dir, name)
  if (!file.exists(path)) stop("Required XPT missing: ", path, call. = FALSE)
  haven::read_xpt(path)
}

DEMO <- read_xpt_local("DEMO_J.XPT")
BMX  <- read_xpt_local("BMX_J.XPT")
DXX  <- read_xpt_local("DXX_J.XPT")

if ("DXDTOPF" %in% names(DXX)) {
  pct_var <- "DXDTOPF"
} else {
  stop("Whole-body % fat (DXDTOPF) not found.", call. = FALSE)
}
dxx_labels <- vapply(DXX, function(x) attr(x, "label", exact = TRUE) %||% "", character(1))
log_msg("DXA percent fat variable:", pct_var, " | Label:", dxx_labels[pct_var])

analytic <- DEMO %>%
  select(SEQN, SDMVPSU, SDMVSTRA, WTMEC2YR, RIAGENDR, RIDAGEYR, RIDRETH1) %>%
  inner_join(BMX %>% select(SEQN, BMXBMI), by = "SEQN") %>%
  inner_join(DXX %>% select(SEQN, !!sym(pct_var)), by = "SEQN") %>%
  rename(bodyfat_pct = !!sym(pct_var)) %>%
  filter(
    RIDAGEYR >= 20, RIDAGEYR <= 59,
    !is.na(BMXBMI), !is.na(bodyfat_pct),
    !is.na(WTMEC2YR), !is.na(SDMVSTRA), !is.na(SDMVPSU)
  )

n_before_outlier_filter <- nrow(analytic)
analytic <- analytic %>%
  filter(bodyfat_pct >= 3, bodyfat_pct <= 65)
n_after_outlier_filter <- nrow(analytic)
outliers_removed <- n_before_outlier_filter - n_after_outlier_filter
if (outliers_removed > 0) {
    log_msg("Removed", outliers_removed, "observations with bodyfat_pct outside [3, 65].")
}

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

eligibles <- DEMO %>% filter(RIDAGEYR >= 20, RIDAGEYR <= 59)
missing_pct <- 100 * (1 - nrow(analytic) / nrow(eligibles))
log_msg(sprintf("Analytic rows: %d; %%BF missing among eligibles: %.1f%%", nrow(analytic), missing_pct))

analytic <- analytic %>%
  mutate(
    strata = SDMVSTRA,
    psu = SDMVPSU,
    weight = WTMEC2YR
  )

# Replicate weights -------------------------------------------------------
build_jackknife <- function(strata, psu, weight) {
  idx_by_stratum <- split(seq_along(strata), strata)
  rep_weights <- list()
  rep_factors <- numeric()
  rep_strata <- numeric()

  for (stratum_name in names(idx_by_stratum)) {
    idx <- idx_by_stratum[[stratum_name]]
    psu_groups <- split(idx, psu[idx])
    n_h <- length(psu_groups)
    if (n_h < 2) next
    scale_up <- n_h / (n_h - 1)
    factor <- (n_h - 1) / n_h

    for (psu_name in names(psu_groups)) {
      drop_idx <- psu_groups[[psu_name]]
      keep_idx <- setdiff(idx, drop_idx)
      w_rep <- weight
      w_rep[drop_idx] <- 0
      w_rep[keep_idx] <- w_rep[keep_idx] * scale_up
      rep_weights[[length(rep_weights) + 1]] <- w_rep
      rep_factors <- c(rep_factors, factor)
      rep_strata <- c(rep_strata, as.numeric(stratum_name))
    }
  }

  list(weights = rep_weights, factors = rep_factors, strata = rep_strata)
}

jackknife <- build_jackknife(analytic$strata, analytic$psu, analytic$weight)

variance_from_replicates <- function(base, rep_mat, factors, strata_ids) {
  if (length(base) == 0) return(numeric())
  vars <- numeric(length(base))
  for (k in seq_along(base)) {
    if (is.na(base[k])) {
      vars[k] <- NA_real_
      next
    }
    var_total <- 0
    valid <- TRUE
    for (s in unique(strata_ids)) {
      idx <- which(strata_ids == s)
      if (!length(idx)) next
      valid_idx <- idx[!is.na(rep_mat[idx, k])]
      if (!length(valid_idx)) {
        valid <- FALSE
        break
      }
      diffs <- rep_mat[valid_idx, k] - base[k]
      fac <- factors[idx[1]]
      var_total <- var_total + fac * sum(diffs^2)
    }
    vars[k] <- if (valid) var_total else NA_real_
  }
  vars
}

degrees_of_freedom <- function(strata, psu, weights) {
  df <- 0
  strata_levels <- unique(strata)
  for (s in strata_levels) {
    idx <- which(strata == s)
    if (!length(idx)) next
    psu_totals <- tapply(weights[idx], psu[idx], sum)
    m <- sum(psu_totals > 0)
    if (m > 1) df <- df + (m - 1)
  }
  df
}

apply_jackknife <- function(stat_fun, mask = NULL) {
  if (is.null(mask)) mask <- rep(TRUE, nrow(analytic))
  base_weights <- analytic$weight * as.numeric(mask)
  result <- stat_fun(base_weights)
  R <- length(jackknife$weights)
  rep_mat <- matrix(NA_real_, nrow = R, ncol = length(result))
  if (R > 0 && length(result) > 0) {
    for (j in seq_len(R)) {
      w_rep <- jackknife$weights[[j]] * as.numeric(mask)
      rep_mat[j, ] <- stat_fun(w_rep)
    }
  }
  vars <- variance_from_replicates(result, rep_mat, jackknife$factors, jackknife$strata)
  list(estimate = result, se = sqrt(vars), replicates = rep_mat)
}

# Correlation -------------------------------------------------------------
weighted_corr_fun <- function(x, y) {
  function(w) {
    if (sum(w) <= 0) return(c(r = NA_real_))
    w_norm <- w / sum(w)
    x_bar <- sum(w_norm * x)
    y_bar <- sum(w_norm * y)
    x_dev <- x - x_bar
    y_dev <- y - y_bar
    var_x <- sum(w_norm * x_dev^2)
    var_y <- sum(w_norm * y_dev^2)
    cov_xy <- sum(w_norm * x_dev * y_dev)
    if (var_x <= 0 || var_y <= 0) return(c(r = NA_real_))
    c(r = cov_xy / sqrt(var_x * var_y))
  }
}

corr_overall <- apply_jackknife(weighted_corr_fun(analytic$BMXBMI, analytic$bodyfat_pct))

corr_by_sex <- lapply(levels(analytic$sex), function(sex_level) {
  mask <- analytic$sex == sex_level
  res <- apply_jackknife(weighted_corr_fun(analytic$BMXBMI, analytic$bodyfat_pct), mask = mask)
  df <- degrees_of_freedom(analytic$strata[mask], analytic$psu[mask], analytic$weight[mask])
  list(group = sex_level, estimate = res$estimate, se = res$se, df = df)
})

df_overall <- degrees_of_freedom(analytic$strata, analytic$psu, analytic$weight)

corr_table <- bind_rows(
  tibble(
    group = "Overall",
    r = corr_overall$estimate,
    se = corr_overall$se,
    df = df_overall,
    lcl = r - 1.96 * se,
    ucl = r + 1.96 * se
  ),
  bind_rows(lapply(corr_by_sex, function(x) {
    tibble(
      group = x$group,
      r = x$estimate,
      se = x$se,
      df = x$df,
      lcl = x$estimate - 1.96 * x$se,
      ucl = x$estimate + 1.96 * x$se
    )
  }))
)

write_csv(corr_table, file.path(tab_dir, "corr_bmi_bodyfat_overall_and_by_sex.csv"))

# BMI class summaries -----------------------------------------------------
groups <- expand.grid(
  BMIclass = levels(analytic$BMIclass),
  sex = levels(analytic$sex),
  stringsAsFactors = FALSE
)

group_mean_fun <- function() {
  function(w) {
    res <- numeric(nrow(groups))
    for (i in seq_len(nrow(groups))) {
      idx <- analytic$BMIclass == groups$BMIclass[i] & analytic$sex == groups$sex[i]
      w_i <- w[idx]
      if (sum(w_i) <= 0) {
        res[i] <- NA_real_
      } else {
        res[i] <- sum(w_i * analytic$bodyfat_pct[idx]) / sum(w_i)
      }
    }
    names(res) <- paste(groups$BMIclass, groups$sex, sep = "|")
    res
  }
}

mean_results <- apply_jackknife(group_mean_fun())

ci_lower <- mean_results$estimate - 1.96 * mean_results$se
ci_upper <- mean_results$estimate + 1.96 * mean_results$se

mean_table <- groups %>%
  mutate(
    mean_bodyfat = as.numeric(mean_results$estimate),
    mean_se = as.numeric(mean_results$se),
    mean_ci_lower = as.numeric(ci_lower),
    mean_ci_upper = as.numeric(ci_upper)
  )

weighted_quantile <- function(x, w, probs) {
  if (sum(w) <= 0) return(rep(NA_real_, length(probs)))
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cum_w <- cumsum(w)
  total_w <- sum(w)
  sapply(probs, function(p) {
    cutoff <- p * total_w
    idx <- which(cum_w >= cutoff)[1]
    x[idx]
  })
}

quantile_table <- groups %>%
  mutate(
    q05 = NA_real_,
    q50 = NA_real_,
    q95 = NA_real_
  )

for (i in seq_len(nrow(groups))) {
  idx <- analytic$BMIclass == groups$BMIclass[i] & analytic$sex == groups$sex[i]
  if (any(idx)) {
    qs <- weighted_quantile(analytic$bodyfat_pct[idx], analytic$weight[idx], c(0.05, 0.5, 0.95))
    quantile_table$q05[i] <- qs[1]
    quantile_table$q50[i] <- qs[2]
    quantile_table$q95[i] <- qs[3]
  }
}

bmi_table <- mean_table %>%
  left_join(quantile_table %>% select(BMIclass, sex, q05, q50, q95), by = c("BMIclass", "sex"))

write_csv(bmi_table, file.path(tab_dir, "bodyfat_by_bmi_class_by_sex.csv"))

# Population counts -------------------------------------------------------
count_table <- analytic %>%
  group_by(BMIclass, sex) %>%
  summarise(
    n_unweighted = n(),
    pop_total = sum(weight),
    .groups = "drop"
  )

write_csv(count_table, file.path(tab_dir, "population_counts_by_group.csv"))

# Linearity check ---------------------------------------------------------
linear_fun <- function(w) {
  if (sum(w) <= 0) {
    return(c("(Intercept)" = NA_real_, "BMXBMI" = NA_real_))
  }
  X <- cbind(1, analytic$BMXBMI)
  colnames(X) <- c("(Intercept)", "BMXBMI")
  XtWX <- tryCatch(crossprod(X, w * X), error = function(e) NULL)
  XtWy <- tryCatch(crossprod(X, w * analytic$bodyfat_pct), error = function(e) NULL)
  if (is.null(XtWX) || is.null(XtWy)) {
    return(c("(Intercept)" = NA_real_, "BMXBMI" = NA_real_))
  }
  XtWX <- XtWX + diag(1e-8, ncol(XtWX))
  coefs <- tryCatch(qr.solve(XtWX, XtWy, tol = 1e-12), error = function(e) rep(NA_real_, 2))
  names(coefs) <- colnames(X)
  coefs
}

quadratic_fun <- function(w) {
  if (sum(w) <= 0) {
    return(c("(Intercept)" = NA_real_, "BMXBMI" = NA_real_, "BMXBMI^2" = NA_real_))
  }
  X <- cbind(1, analytic$BMXBMI, analytic$BMXBMI^2)
  colnames(X) <- c("(Intercept)", "BMXBMI", "BMXBMI^2")
  XtWX <- tryCatch(crossprod(X, w * X), error = function(e) NULL)
  XtWy <- tryCatch(crossprod(X, w * analytic$bodyfat_pct), error = function(e) NULL)
  if (is.null(XtWX) || is.null(XtWy)) {
    return(c("(Intercept)" = NA_real_, "BMXBMI" = NA_real_, "BMXBMI^2" = NA_real_))
  }
  XtWX <- XtWX + diag(1e-8, ncol(XtWX))
  coefs <- tryCatch(qr.solve(XtWX, XtWy, tol = 1e-12), error = function(e) rep(NA_real_, 3))
  names(coefs) <- colnames(X)
  coefs
}

linear_results <- apply_jackknife(linear_fun)
quadratic_results <- apply_jackknife(quadratic_fun)

quad_beta2 <- quadratic_results$estimate["BMXBMI^2"]
quad_se2 <- quadratic_results$se["BMXBMI^2"]
quad_df <- df_overall
quad_t <- quad_beta2 / quad_se2
quad_p <- 2 * stats::pt(-abs(quad_t), df = quad_df)

linear_t_value <- if (is.na(linear_results$se["BMXBMI"])) NA_real_ else linear_results$estimate["BMXBMI"] / linear_results$se["BMXBMI"]

linearity_table <- tibble(
  model = c("Linear", "Quadratic"),
  term = c("BMXBMI", "BMXBMI^2"),
  estimate = c(linear_results$estimate["BMXBMI"], quad_beta2),
  se = c(linear_results$se["BMXBMI"], quad_se2),
  df = quad_df,
  t_value = c(linear_t_value, quad_t),
  p_value = c(NA_real_, quad_p)
)

loess_fit <- stats::loess(bodyfat_pct ~ BMXBMI, data = analytic, weights = analytic$weight, span = 0.75, degree = 2)
bmi_grid <- seq(min(analytic$BMXBMI), max(analytic$BMXBMI), length.out = 100)
pred_linear <- linear_results$estimate["(Intercept)"] + linear_results$estimate["BMXBMI"] * bmi_grid
pred_loess <- predict(loess_fit, newdata = data.frame(BMXBMI = bmi_grid))
max_abs_diff <- max(abs(pred_loess - pred_linear), na.rm = TRUE)

linearity_table <- bind_rows(
  linearity_table,
  tibble(
    model = "LOESS_vs_linear",
    term = "max_abs_diff",
    estimate = max_abs_diff,
    se = NA_real_,
    df = NA_real_,
    t_value = NA_real_,
    p_value = NA_real_
  )
)

write_csv(linearity_table, file.path(tab_dir, "linearity_results.csv"))

# Scatter plot ------------------------------------------------------------
scatter_plot <- ggplot(analytic, aes(BMXBMI, bodyfat_pct, weight = weight)) +
  geom_point(alpha = 0.25, size = 0.6, color = "#3366AA") +
  geom_smooth(method = "loess", se = FALSE, color = "#AA3333") +
  facet_wrap(~sex, nrow = 1) +
  labs(
    title = "NHANES 2017-2018 (Adults 20-59)",
    x = "BMI (kg/m^2)",
    y = "% Body Fat (DXA)"
  ) +
  theme_minimal(base_size = 12)

ggsave(file.path(fig_dir, "bmi_vs_bodyfat_plot_sex_facets.png"), scatter_plot, width = 10, height = 4, dpi = 300)

# Save analytic dataset for downstream visualization
saveRDS(analytic, file.path(repo_dir, "data", "derived", "analytic_2017_2018.rds"))

# Diagnostics -------------------------------------------------------------
methods_lines <- c(
  "NHANES 2017-2018 (cycle J); adults 20-59 years.",
  paste("DXA whole-body percent fat variable:", pct_var),
  "Design: MEC weights (WTMEC2YR), strata (SDMVSTRA), PSU (SDMVPSU); jackknife linearization.",
  sprintf("Analytic sample: n=%d; %%BF missing among eligibles: %.1f%%.", nrow(analytic), missing_pct)
)

writeLines(methods_lines, file.path(reports_dir, "methods.txt"))

# Sanity checks -----------------------------------------------------------
median_male <- bmi_table$q50[bmi_table$sex == "Male" & bmi_table$BMIclass == "Normal"]
median_female <- bmi_table$q50[bmi_table$sex == "Female" & bmi_table$BMIclass == "Normal"]

mean_normal_male <- bmi_table$mean_bodyfat[bmi_table$sex == "Male" & bmi_table$BMIclass == "Normal"]
mean_ob3_male <- bmi_table$mean_bodyfat[bmi_table$sex == "Male" & bmi_table$BMIclass == "Obesity III"]
diff_male <- mean_ob3_male - mean_normal_male

mean_normal_female <- bmi_table$mean_bodyfat[bmi_table$sex == "Female" & bmi_table$BMIclass == "Normal"]
mean_ob3_female <- bmi_table$mean_bodyfat[bmi_table$sex == "Female" & bmi_table$BMIclass == "Obesity III"]
diff_female <- mean_ob3_female - mean_normal_female

stopifnot(
  median_male >= 18, median_male <= 30,
  median_female >= 28, median_female <= 42,
  diff_male >= 8,
  diff_female >= 8
)

sanity_checks_text <- c(
  paste("Median %BF Male (Normal BMI):", round(median_male, 2)),
  paste("Median %BF Female (Normal BMI):", round(median_female, 2)),
  paste("Mean %BF Diff (Obesity III - Normal) Male:", round(diff_male, 2)),
  paste("Mean %BF Diff (Obesity III - Normal) Female:", round(diff_female, 2))
)

writeLines(sanity_checks_text, file.path(log_dir, "sanity_checks.txt"))

log_msg("Analysis complete. Outputs written to", out_dir)
