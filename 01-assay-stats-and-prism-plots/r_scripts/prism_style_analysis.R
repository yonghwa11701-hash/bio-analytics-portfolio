#!/usr/bin/env Rscript
# Project 1 (R Track): Independent statistical verification & publication-grade ggplot2 Prism-style figures

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
  library(RColorBrewer)
})

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else file.path(getwd(), "01-assay-stats-and-prism-plots", "r_scripts")
base_dir <- normalizePath(file.path(script_dir, ".."))
qpcr <- read.csv(file.path(base_dir, "data", "qpcr_expression.csv"), stringsAsFactors = FALSE)
dr   <- read.csv(file.path(base_dir, "data", "dose_response.csv"), stringsAsFactors = FALSE)
out_dir <- file.path(base_dir, "outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Preserve logical treatment order
grp_order <- c("Vehicle", "Compound_A_0.1uM", "Compound_A_1.0uM", "Compound_B_1.0uM", "Compound_C_1.0uM")
qpcr$treatment <- factor(qpcr$treatment, levels = grp_order)

# 1. One-way ANOVA + Tukey HSD on log2_fold_change (variance-stabilized ddCt)
fit_aov <- aov(log2_fold_change ~ treatment, data = qpcr)
aov_sum <- summary(fit_aov)[[1]]
tukey_df <- as.data.frame(TukeyHSD(fit_aov)$treatment)
tukey_df$comparison <- rownames(tukey_df)
tukey_df$anova_F <- aov_sum$`F value`[1]
tukey_df$anova_p <- aov_sum$`Pr(>F)`[1]
write.csv(tukey_df, file.path(out_dir, "r_tukey_verification.csv"), row.names = FALSE)

# 2. Summary stats for plotting
agg <- aggregate(fold_change ~ treatment, data = qpcr, FUN = function(x) c(mean = mean(x), sd = sd(x)))
plot_df <- data.frame(
  treatment = agg$treatment,
  mean = agg$fold_change[, "mean"],
  sd = agg$fold_change[, "sd"]
)

# 3. Publication-grade Prism-style ggplot2 figure
p_qpcr <- ggplot() +
  geom_col(
    data = plot_df,
    aes(x = treatment, y = mean, fill = treatment),
    width = 0.6, color = "#222222", alpha = 0.85
  ) +
  geom_errorbar(
    data = plot_df,
    aes(x = treatment, ymin = pmax(0, mean - sd), ymax = mean + sd),
    width = 0.18, linewidth = 0.7, color = "#222222"
  ) +
  geom_jitter(
    data = qpcr,
    aes(x = treatment, y = fold_change),
    width = 0.12, size = 2.2, shape = 21, fill = "white", color = "#111111", stroke = 0.8
  ) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#666666") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "RT-qPCR CDKN1A Induction (R ggplot2 Verification)",
    subtitle = sprintf("One-way ANOVA on log2(FC): F = %.2f, p = %.2e (n = 6 biological replicates)",
                       aov_sum$`F value`[1], aov_sum$`Pr(>F)`[1]),
    x = NULL,
    y = expression(bold("Relative Expression (" * 2^{-Delta*Delta*C[t]} * ")"))
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1, color = "#111111"),
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(out_dir, "r_qpcr_ggplot.png"), plot = p_qpcr, width = 7.5, height = 4.8, dpi = 300)
ggsave(file.path(out_dir, "r_qpcr_ggplot.pdf"), plot = p_qpcr, width = 7.5, height = 4.8)

# 4. Dose-response ggplot2 summary
dr_agg <- aggregate(viability_pct ~ compound + conc_uM, data = dr, FUN = function(x) c(mean = mean(x), sd = sd(x)))
dr_df <- data.frame(
  compound = dr_agg$compound,
  conc_uM = dr_agg$conc_uM,
  mean = dr_agg$viability_pct[, "mean"],
  sd = dr_agg$viability_pct[, "sd"]
)

p_dr <- ggplot(dr_df, aes(x = conc_uM, y = mean, color = compound, shape = compound)) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "#666666") +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.08, linewidth = 0.6) +
  geom_line(linewidth = 1.0, alpha = 0.85) +
  geom_point(size = 2.6) +
  scale_x_log10(labels = label_number(drop0trailing = TRUE)) +
  scale_color_brewer(palette = "Dark2") +
  labs(
    title = "Kinase Inhibitor Dose-Response Profiles (R ggplot2)",
    x = "Concentration (uM, log10 scale)",
    y = "Cell Viability (% of DMSO Control)",
    color = NULL, shape = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

ggsave(file.path(out_dir, "r_dose_response_ggplot.png"), plot = p_dr, width = 7.5, height = 4.8, dpi = 300)
cat("[Project 1 R] Generated ggplot2 plots and Tukey verification table.\n")
