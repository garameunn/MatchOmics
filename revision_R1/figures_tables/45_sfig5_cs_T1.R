## ============================================================
##  45_sfig5_cs_T1.R — Supplementary Figure 4
##  Type-1 error under manuscript Scenario 4 (internal S5) against the share of the non-marker liability
##  variance explained by the confounder (0.1 = setting of all scenarios; 0.2, 0.3; 0.5 shaded = stress
##  test), N = 1,000, 2,000 replicates; rows = prevalence, columns = all taxa / 20 most confounded taxa.
##  Lines: LR-PSspline vs GEE-EXW with a 0.3 caliper only; GEE curve = independence
##  working correlation, as in Figure 2 (R1 convention; exchangeable differs by <= 0.001).
##  Source: results/v6_summary/summary_S5_cs_curve_ind.csv (43_summarize_S5_cs_curve_ind.R)
##  Output (new): manuscript/Figures_rev3/SFig5.png
##  Run from the project root:  & "C:\R\R-4.3.1\bin\Rscript.exe" code\45_sfig5_cs_T1.R
## ============================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
fig_out <- "manuscript/Figures_rev3"
dir.create(fig_out, showWarnings = FALSE, recursive = TRUE)

m   <- c("MatchOmics-0.3-ind", "LR-PSspline")
lab <- setNames(c("GEE-EXW (cal = 0.3)", "LR-PSspline"), m)
col <- setNames(c("#D32F2F", "#0072B2"), m)
lty <- setNames(c("solid", "dotdash"), m)
lw  <- setNames(c(1.1, 0.55), m)
pt  <- setNames(c(2.4, 1.6), m)

d <- read.csv("results/v6_summary/summary_S5_cs_curve_ind.csv") %>%
  filter(method %in% m) %>%
  mutate(method = factor(method, levels = m),
         subset = factor(ifelse(subset == "all", "All taxa", "Top 20"), levels = c("All taxa", "Top 20")),
         rate_lab = paste0("Prevalence ", rate))
stopifnot(nrow(d) == 4 * 3 * 2 * 2)

p <- ggplot(d, aes(cs, T1, color = method, linetype = method, linewidth = method, group = method)) +
  annotate("rect", xmin = 0.4, xmax = 0.55, ymin = -Inf, ymax = Inf, fill = "gray90") +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "gray40", linewidth = 0.4) +
  geom_line() + geom_point(aes(size = method), show.legend = FALSE) +
  scale_x_continuous(breaks = c(0.1, 0.2, 0.3, 0.5), limits = c(0.08, 0.55)) +
  scale_color_manual(values = col, labels = lab) + scale_linetype_manual(values = lty, labels = lab) +
  scale_linewidth_manual(values = lw, labels = lab) + scale_size_manual(values = pt, guide = "none") +
  facet_grid(rate_lab ~ subset) +
  labs(x = "Share of the non-marker liability variance explained by the confounder",
       y = "Empirical type-1 error", color = NULL, linetype = NULL, linewidth = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.key.width = unit(1.8, "cm"),
        strip.background = element_rect(fill = "gray92"), strip.text = element_text(size = 9, face = "bold"),
        panel.grid.minor = element_blank(), axis.text = element_text(size = 8))
ggsave(file.path(fig_out, "SFig5.png"), p, width = 7.5, height = 7, dpi = 300)
message("saved SFig5.png")
