suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(grid)
})

repo_dir <- Sys.getenv("REPO_DIR", unset = getwd())
tables_dir <- file.path(repo_dir, "outputs", "tables")
figures_dir <- file.path(repo_dir, "outputs", "figures")
derived_dir <- file.path(repo_dir, "data", "derived")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

corr <- read_csv(file.path(tables_dir, "corr_bmi_bodyfat_overall_and_by_sex.csv"), show_col_types = FALSE)
bmi <- read_csv(file.path(tables_dir, "bodyfat_by_bmi_class_by_sex.csv"), show_col_types = FALSE)
pop <- read_csv(file.path(tables_dir, "population_counts_by_group.csv"), show_col_types = FALSE)

analytic_path <- file.path(derived_dir, "analytic_2017_2018.rds")
if (file.exists(analytic_path)) {
  analytic <- readRDS(analytic_path)
} else {
  stop("Derived analytic dataset not found:", analytic_path)
}

corr$group <- factor(corr$group, levels = c("Overall", "Male", "Female"))
bmi$BMIclass <- factor(bmi$BMIclass, levels = c("Under", "Normal", "Overweight", "Obesity I", "Obesity II", "Obesity III"))

plot_corr <- ggplot(corr, aes(x = r, y = fct_rev(group))) +
  geom_pointrange(aes(xmin = lcl, xmax = ucl)) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "Correlation (r) with 95% CI", y = NULL, title = "BMI vs DXA % Body Fat") +
  theme_minimal(base_size = 12)

plot_mean <- ggplot(bmi, aes(BMIclass, mean_bodyfat, color = sex)) +
  geom_pointrange(aes(ymin = mean_ci_lower, ymax = mean_ci_upper), position = position_dodge(width = 0.6)) +
  labs(x = NULL, y = "% Body Fat (mean ± 95% CI)", title = "Mean %BF by BMI Class and Sex") +
  scale_y_continuous(limits = c(5, 60)) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

plot_quant <- ggplot(bmi, aes(BMIclass, color = sex)) +
  geom_linerange(aes(ymin = q05, ymax = q95), position = position_dodge(width = 0.6)) +
  geom_point(aes(y = q50), position = position_dodge(width = 0.6)) +
  labs(x = NULL, y = "% Body Fat (5th-95th; dot = median)", title = "Percentile Spread by BMI Class") +
  scale_y_continuous(limits = c(5, 60)) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

plot_scatter <- ggplot(analytic, aes(BMXBMI, bodyfat_pct, weight = weight)) +
  geom_point(alpha = 0.25, size = 0.6, color = "#3366AA") +
  geom_smooth(method = "loess", se = FALSE, color = "#AA3333") +
  facet_wrap(~sex, nrow = 1) +
  labs(x = "BMI (kg/m^2)", y = "% Body Fat (DXA)", title = "Scatter with weighted smoother") +
  theme_minimal(base_size = 12)

caption_text <- "NHANES 2017-2018; adults 20-59; design-based estimates (jackknife)."

render_combined <- function(device = c("png", "pdf"), path) {
  device <- match.arg(device)
  if (device == "png") {
    png(path, width = 2200, height = 2600, res = 200)
  } else {
    pdf(path, width = 11, height = 13)
  }
  on.exit(dev.off(), add = TRUE)

  grid.newpage()
  lay <- grid.layout(nrow = 3, ncol = 2, heights = unit(c(1.2, 1.6, 2.0), "null"))
  pushViewport(viewport(layout = lay))
  print(plot_corr, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
  print(plot_mean, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(plot_quant, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(plot_scatter, vp = viewport(layout.pos.row = 3, layout.pos.col = 1:2))
  grid.text(caption_text, y = unit(0.02, "npc"), gp = gpar(fontsize = 10))
  upViewport()
}

png_path <- file.path(figures_dir, "nhanes_bmi_bodyfat_visualization.png")
pdf_path <- file.path(figures_dir, "nhanes_bmi_bodyfat_visualization.pdf")

render_combined("png", png_path)
render_combined("pdf", pdf_path)

cat("Wrote:\n", png_path, "\n", pdf_path, "\n", sep = "")
