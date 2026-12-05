## ============================================================
##  57_fig2_original_methods.R — Figure 2 with the four methods of the original submission (2026-12-04)
##  F: Scenario 1 and Scenario 4 (S5), N = 1,000 ; G: original layout, Scenario 1 by N
##  Data: v3_summary/summary_v3_long.csv (S1), v4_summary/summary_v4N_S5_long.csv (S5); exchangeable GEE.
##  Output (new): manuscript/Figures_rev3/Fig2_F_orig4_S1S4.png, Fig2_G_orig4_S1_byN.png
##  Run from the project root.
## ============================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
cols <- c("N", "scenario", "rate", "subset", "method", "AdjPw")
d <- rbind(read.csv("results/v3_summary/summary_v3_long.csv")[, cols],
           read.csv("results/v4_summary/summary_v4N_S5_long.csv")[, cols])
lab <- c(wrep_cal0.3_ex = "GEE-EXW (cal = 0.3)", worep_cal0.3_ex = "GEE-EXWO (cal = 0.3)",
         wrep_nocal_ex = "GEE-EXW (no caliper)", LR_PS = "LR-PS")
col <- setNames(c("#D32F2F", "#009E73", "#E69F00", "#222222"), lab)
lty <- setNames(c("solid", "42", "42", "solid"), lab)
lwd <- setNames(c(1.3, 0.7, 0.7, 0.7), lab)
d <- d %>% filter(method %in% names(lab)) %>%
  mutate(method = factor(lab[method], levels = lab),
         subset = factor(ifelse(subset == "all", "All taxa", "Top 20"), levels = c("All taxa", "Top 20")))
stopifnot(!anyNA(d$AdjPw))
draw <- function(x, rows) {
  ggplot(x, aes(rate, AdjPw, colour = method, linetype = method, linewidth = method)) +
    geom_line(data = ~ filter(.x, method != lab[1])) + geom_point(data = ~ filter(.x, method != lab[1]), size = 1.8, show.legend = FALSE) +
    geom_line(data = ~ filter(.x, method == lab[1])) + geom_point(data = ~ filter(.x, method == lab[1]), size = 2.4, show.legend = FALSE) +
    facet_grid(reformulate("subset", rows)) +
    scale_x_continuous(breaks = c(0.1, 0.2, 0.3)) +
    scale_colour_manual(values = col, breaks = unname(lab)) + scale_linetype_manual(values = lty, breaks = unname(lab)) +
    scale_linewidth_manual(values = lwd, breaks = unname(lab)) +
    labs(x = "Prevalence rate", y = "Adjusted power", colour = NULL, linetype = NULL, linewidth = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.key.width = unit(1.5, "cm"), panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "gray92"), strip.text = element_text(face = "bold")) +
    guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), linewidth = guide_legend(nrow = 2))
}
f <- d %>% filter(N == 1000, scenario %in% c("S1", "S5")) %>%
  mutate(scen = factor(c(S1 = "Scenario 1", S5 = "Scenario 4")[scenario], levels = c("Scenario 1", "Scenario 4")))
g <- d %>% filter(scenario == "S1") %>% mutate(size = factor(paste("N =", N), levels = paste("N =", c(200, 500, 1000))))
ggsave("manuscript/Figures_rev3/Fig2_F_orig4_S1S4.png", draw(f, "scen"), width = 7, height = 6.3, dpi = 300)
ggsave("manuscript/Figures_rev3/Fig2_G_orig4_S1_byN.png", draw(g, "size"), width = 7, height = 8, dpi = 300)
print(f %>% select(scen, subset, rate, method, AdjPw) %>% tidyr::pivot_wider(names_from = method, values_from = AdjPw) %>% as.data.frame(), digits = 3)
print(g %>% filter(N < 1000) %>% select(size, subset, rate, method, AdjPw) %>% tidyr::pivot_wider(names_from = method, values_from = AdjPw) %>% as.data.frame(), digits = 3)
