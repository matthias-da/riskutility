## Figure 8: share of flagged records by age and education at kappa = 10 (50 runs), from
## results/O_sim_checks.rds (run O_sim_checks.R first). Points: mean share over the runs; bars: one
## standard deviation across runs.
suppressPackageStartupMessages(library(ggplot2))
here <- function(...) file.path("paper/rapid", ...)
sh <- readRDS(here("results", "O_sim_checks.rds"))$share
s <- aggregate(cbind(flag, Freq) ~ age + education, sh, mean); s$sd <- aggregate(flag ~ age + education, sh, sd)$flag
s$n_runs <- aggregate(flag ~ age + education, sh, length)$flag; print(s)
s$education <- factor(s$education, c("low", "medium", "high"), paste(c("Low", "Medium", "High"), "education"))
p <- ggplot(s, aes(age, flag, group = 1)) + geom_line(colour = "grey60") +
  geom_errorbar(aes(ymin = pmax(0, flag - sd), ymax = pmin(1, flag + sd)), width = 0.15, colour = "grey35") +
  geom_point(size = 1.8, colour = "#0072B2") + facet_wrap(~education) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) + labs(x = "Age", y = "Share of flagged records") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.spacing = unit(1, "lines"),
                                        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(here("results", "plot_sim3_flag_share.pdf"), p, width = 6.5, height = 2.8)
