## L_band_figures.R -- figures that explain the band rule for continuous sensitive attributes
## (Section 2.3).
##   A  anatomy of a record : marginal and predictive density, band, gain ruler (schematic,
##                            the three records of the toy example in Section 2.6; after a
##                            figure by Oscar Thees, 2026-12-07). Figure 3 of the manuscript,
##                            written to results/plot_band_anatomy.pdf
##   D  band scales         : half the band width and baseline by position of the true value
##                            for the four scales of Table 1 (simulation design, kappa = 10;
##                            after two figures by Oscar Thees). Appendix figure, written to
##                            results/plot_band_scales.pdf, curves in
##                            results/L_band_scales.csv
##   B  band construction   : equal bands on the normal-score scale mapped to original units
##                            (schematic, same lognormal income). Draft, not in the manuscript
##   C  gain plane          : confidence g against baseline b for every record, categorical and
##                            continuous attribute side by side (simulation design, kappa = 10).
##                            Draft, not in the manuscript
## Usage (from repo root): Rscript paper/rapid/L_band_figures.R [pkg_path|-] [drafts]
## Without "drafts" only the two manuscript figures (A and D) are written.
args <- commandArgs(trailingOnly = TRUE)
pkg <- if (length(args) >= 1 && nzchar(args[1]) && args[1] != "-") args[1] else NA
drafts <- length(args) >= 2 && args[2] == "drafts"
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
here <- function(...) file.path("paper/rapid", ...)
out  <- function(...) here("results", "band_figure_drafts", ...)
if (drafts) dir.create(out(), showWarnings = FALSE, recursive = TRUE)

col_att <- "#2a78d6"   # attacker (confidence g)
col_flag <- "#d9622b"  # threshold / flagged
col_marg <- "grey45"   # marginal distribution (baseline b)
ink <- "grey15"; ink2 <- "grey40"
tau <- 0.3; h <- sqrt(2) * qnorm(0.55)
theme_set(theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.25,
        colour = "grey90"), plot.title = element_text(size = 9, face = "bold", colour = ink),
        plot.subtitle = element_text(size = 8, colour = ink2), axis.title = element_text(colour = ink2),
        plot.tag = element_text(face = "bold", size = 10)))
cap <- function(txt, ...) plot_annotation(caption = txt, ..., theme = theme(plot.caption =
  element_text(size = 7, colour = ink2, hjust = 0)))
save_fig <- function(p, name, w, hgt) {
  ggsave(out(paste0(name, ".pdf")), p, width = w, height = hgt, device = cairo_pdf)
  ggsave(out(paste0(name, ".png")), p, width = w, height = hgt, dpi = 300, bg = "white")
}

## ---- shared schematic: lognormal income, the three records of the toy example ---------------
mu <- log(40000); sg <- 0.5
zsc <- function(y) (log(y) - mu) / sg
rec <- data.frame(id = 1:3, y = c(50000, 35000, 80000), g = c(0.42, 0.30, 0.20),
                  pmed = c(48500, 39000, 88000))         # medians of the predictive distributions
rec$lo <- exp(mu + sg * (zsc(rec$y) - h)); rec$hi <- exp(mu + sg * (zsc(rec$y) + h))
rec$b <- plnorm(rec$hi, mu, sg) - plnorm(rec$lo, mu, sg)
## spread of each (lognormal) predictive distribution such that its mass in the band is g
rec$psd <- mapply(function(lo, hi, m, g) {
  f <- function(s) plnorm(hi, log(m), s) - plnorm(lo, log(m), s) - g
  s <- seq(0.01, 1.5, by = 0.001); v <- f(s)
  i <- max(which(v[-1] * v[-length(v)] <= 0))            # the widest spread that gives g
  uniroot(f, s[c(i, i + 1)])$root
}, rec$lo, rec$hi, rec$pmed, rec$g)
rec$bd <- round(rec$b, 2)                                # as printed in the toy example
rec$r <- (rec$g - rec$bd) / (1 - rec$bd); rec$flag <- rec$r > tau
print(rec, digits = 3)

## ---- Figure A: anatomy of a record (Figure 3 of the manuscript) -----------------------------
xs <- seq(5000, 140000, length.out = 800)
topA <- max(sapply(1:3, function(k) max(dlnorm(xs, log(rec$pmed[k]), rec$psd[k]))))
fmt <- function(v) format(round(v, -2), big.mark = ",")
lab_marg <- expression("Original values (area in band: " * b[i] * ")")
lab_pred <- expression("Attacker's predictive distribution (area in band: " * g[i] * ")")
dens_A <- function(k) {
  d <- rec[k, ]
  dens <- data.frame(x = xs, marg = dlnorm(xs, mu, sg), pred = dlnorm(xs, log(d$pmed), d$psd))
  inb <- data.frame(x = seq(d$lo, d$hi, length.out = 80))
  inb$marg <- dlnorm(inb$x, mu, sg); inb$pred <- dlnorm(inb$x, log(d$pmed), d$psd)
  stopifnot(all(inb$pred >= inb$marg))       # nested areas: grey is b, grey and blue is g
  ggplot(dens, aes(x / 1000)) +
    annotate("rect", xmin = d$lo / 1000, xmax = d$hi / 1000, ymin = 0, ymax = topA * 1.12,
             fill = "grey92") +
    geom_area(data = inb, aes(y = pred), fill = col_att, alpha = 0.55) +
    geom_area(data = inb, aes(y = marg), fill = col_marg, alpha = 0.8) +
    geom_line(aes(y = marg, colour = "marg"), linewidth = 0.5) +
    geom_line(aes(y = pred, colour = "pred"), linewidth = 0.7) +
    annotate("segment", x = d$y / 1000, xend = d$y / 1000, y = 0, yend = topA * 1.12,
             linetype = "22", linewidth = 0.35, colour = ink) +
    annotate("text", x = d$y / 1000, y = topA * 1.2, parse = TRUE, size = 2.6, colour = ink,
             label = sprintf('y[%d] == "%s"', k, format(d$y, big.mark = ","))) +
    scale_colour_manual(NULL, breaks = c("marg", "pred"), labels = c(lab_marg, lab_pred),
                        values = c(marg = col_marg, pred = col_att)) +
    scale_y_continuous(NULL, breaks = NULL, expand = expansion(c(0, 0.02))) +
    scale_x_continuous(if (k == 2) "Income (thousands)" else "", breaks = seq(20, 120, 20),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, topA * 1.27), clip = "off") +
    labs(title = sprintf("Record %d", k),
         subtitle = bquote(B[.(k)] == .(sprintf("(%s, %s)", fmt(d$lo), fmt(d$hi))))) +
    theme(panel.grid.major.y = element_blank())
}
## gain ruler on the probability scale: 0 ... b ... g ... 1, mark at b + tau (1 - b)
ruler_A <- function(k) {
  d <- rec[k, ]; thr <- d$b + tau * (1 - d$b)
  ggplot() +
    annotate("segment", x = 0, xend = 1, y = 0, yend = 0, linewidth = 2.2, colour = "grey88",
             lineend = "round") +
    annotate("segment", x = 0, xend = d$b, y = 0, yend = 0, linewidth = 2.2, colour = col_marg) +
    annotate("segment", x = d$b, xend = d$g, y = 0, yend = 0, linewidth = 2.2, colour = col_att) +
    annotate("segment", x = thr, xend = thr, y = -0.6, yend = 0.6, linewidth = 0.6,
             colour = col_flag) +
    annotate("text", x = thr, y = 1.45, label = "threshold", size = 2.4, colour = ink) +
    annotate("text", x = 0, y = -1.6, hjust = 0, parse = TRUE, size = 2.5, colour = ink,
             label = sprintf('b[%d] == "%.2f"', k, d$b)) +
    annotate("text", x = max(d$g - 0.05, 0.31), y = -1.6, hjust = 0, parse = TRUE, size = 2.5,
             colour = ink, label = sprintf('g[%d] == "%.2f"', k, d$g)) +
    scale_x_continuous(bquote(r[.(k)] == .(sprintf("%.2f: %s", d$r,
                         if (d$flag) "at risk" else "not at risk"))),
                       limits = c(0, 1), breaks = c(0, 1), labels = c("0", "1"),
                       expand = expansion(c(0.03, 0.03))) +
    scale_y_continuous(NULL, limits = c(-2.5, 2.1), breaks = NULL) +
    theme(panel.grid = element_blank(), axis.text.x = element_text(size = 7, colour = ink2),
          axis.title.x = element_text(size = 8, colour = ink, margin = margin(t = -4)))
}
figA <- wrap_plots(c(list(guide_area()), lapply(1:3, dens_A), lapply(1:3, ruler_A)),
                   design = "AAA\nBCD\nEFG", heights = c(0.3, 4, 1.25), guides = "collect") &
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.key.width = unit(14, "pt"),
        legend.text = element_text(size = 7.5, colour = ink), plot.margin = margin(3, 7, 2, 5))
## manuscript figure at text width (438 pt)
fig3 <- here("results", "plot_band_anatomy.pdf")
ggsave(fig3, figA, width = 6.06, height = 3.45, device = cairo_pdf)
cat("written", fig3, "\n")

## ---- Figure D: the four band scales along the distribution (appendix figure) ----------------
## Half the band width in original units and baseline b by position of the true value, for the
## income and the health score of the simulation design (kappa = 10). Relative and absolute band
## calibrated to a mean baseline of 0.10 (band_types.R). After two figures by Oscar Thees,
## 2026-12-07.
if (!is.na(pkg)) suppressPackageStartupMessages(devtools::load_all(pkg, quiet = TRUE)) else
  suppressPackageStartupMessages(library(riskutility))
source(here("simulate_microdata.R")); source(here("band_types.R"))
big <- simulate_microdata(n = 100000, dep = 10, seed = 2026)
pr <- seq(0.01, 0.99, by = 0.005)
scale_lab <- c(normal = "Normal score (reference)", rank = "Rank", pct = "Relative value",
               abs = "Absolute value")
scale_col <- c(normal = "#0072B2", rank = "#D55E00", pct = "#009E73", abs = "#CC79A7")
scale_lty <- c(normal = "solid", rank = "solid", pct = "42", abs = "12")
scale_lwd <- c(normal = 0.85, rank = 0.55, pct = 0.55, abs = 0.65)
tolD <- list()
geomD <- do.call(rbind, lapply(c("income", "health_score"), function(v) {
  y <- big[[v]]; yq <- as.numeric(quantile(y, pr))
  eps <- c(pct = calibrate_eps(y, "symmetric"), abs = calibrate_eps(y, "absolute"))
  tolD[[v]] <<- eps
  bb <- list(
    normal = riskutility:::.rapid_band_bounds_scale(yq, y, "normal", h),
    rank   = riskutility:::.rapid_band_bounds_scale(yq, y, "rank", 0.05),
    pct    = riskutility:::.rapid_band_bounds(yq, "symmetric", eps[["pct"]], 0.01),
    abs    = riskutility:::.rapid_band_bounds(yq, "absolute", eps[["abs"]], 0.01))
  do.call(rbind, lapply(names(bb), function(s) data.frame(var = v, scale = s, p = pr * 100,
    y = yq, lo = bb[[s]]$lo, hi = bb[[s]]$hi, half = (bb[[s]]$hi - bb[[s]]$lo) / 2,
    b = share_in(bb[[s]]$lo, bb[[s]]$hi, y))))
}))
geomD$half[!is.finite(geomD$half)] <- NA   # the rank band is open-ended within h of either end
write.csv(geomD, here("results", "L_band_scales.csv"), row.names = FALSE)
cat("calibrated tolerances:\n"); print(tolD)
print(reshape(subset(geomD, p %in% c(1, 5, 10, 25, 50, 75, 90, 95, 99), c(var, scale, p, half, b)),
              idvar = c("var", "scale"), timevar = "p", direction = "wide"), digits = 3)
geomD$scale <- factor(geomD$scale, levels = c("abs", "pct", "rank", "normal"))  # reference on top
panel_D <- function(v, what, ylab, title, log = FALSE, div = 1, xlab = NULL) {
  d <- subset(geomD, var == v); d$val <- d[[what]] / div
  sc <- function(f, values) f(NULL, values = values, labels = scale_lab, breaks = names(scale_lab))
  p <- ggplot(d, aes(p, val, colour = scale, linetype = scale, linewidth = scale)) +
    geom_line(na.rm = TRUE) +
    sc(scale_colour_manual, scale_col) + sc(scale_linetype_manual, scale_lty) +
    sc(scale_linewidth_manual, scale_lwd) +
    scale_x_continuous(xlab, breaks = seq(0, 100, 25), limits = c(0, 100)) + labs(title = title) +
    theme(axis.title = element_text(size = 8))
  if (log) p + scale_y_log10(ylab) else p + scale_y_continuous(ylab, limits = c(0, NA))
}
xl <- "Position of the true value (percentile)"
figD <- wrap_plots(list(guide_area(),
  panel_D("income", "half", "Half the band width (thousands)", "(a) Income: band width",
          log = TRUE, div = 1000),
  panel_D("income", "b", expression("Baseline " * b[i]), "(b) Income: baseline"),
  panel_D("health_score", "half", "Half the band width (points)",
          "(c) Health score: band width", xlab = xl),
  panel_D("health_score", "b", expression("Baseline " * b[i]), "(d) Health score: baseline",
          xlab = xl)), design = "AA\nBC\nDE", heights = c(0.25, 4, 4), guides = "collect") &
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.key.width = unit(22, "pt"),
        legend.text = element_text(size = 7.5, colour = ink))
figS <- here("results", "plot_band_scales.pdf")
ggsave(figS, figD, width = 6.06, height = 4.4, device = cairo_pdf)
cat("written", figS, "\n")
if (!drafts) quit(save = "no", status = 0)
ggsave(out("A_anatomy.png"), figA, width = 6.06, height = 3.45, dpi = 300, bg = "white")

## ---- Figure B: band construction on the normal-score scale ----------------------------------
xb <- seq(8000, 130000, length.out = 600)
curve <- data.frame(x = xb, z = zsc(xb))
zr <- zsc(rec$y)
strips <- do.call(rbind, lapply(1:3, function(k) data.frame(id = k,
  x = c(8000, rec$lo[k], rec$lo[k], rec$hi[k], rec$hi[k], 8000),
  z = c(zr[k] - h, zr[k] - h, -2.6, -2.6, zr[k] + h, zr[k] + h))))
main <- ggplot(curve, aes(x / 1000, z)) +
  geom_polygon(data = strips, aes(group = id), fill = col_att, alpha = 0.22) +
  geom_line(linewidth = 0.7, colour = ink) +
  geom_point(data = data.frame(x = rec$y, z = zr), size = 1.6, colour = ink) +
  annotate("text", x = rec$y / 1000 - 2.5, y = zr + 0.34, label = paste("Record", c(1, 2, 3)),
           size = 2.5, hjust = 1, colour = ink) +
  annotate("text", x = 104, y = 1.5, hjust = 0, size = 2.6, colour = ink2, lineheight = 0.9,
           label = "normal score\nof the original values") +
  annotate("text", x = (rec$lo + rec$hi) / 2000, y = -2.38, size = 2.4, colour = ink,
           label = sprintf("%.1f wide", (rec$hi - rec$lo) / 1000)) +
  scale_x_continuous(NULL, limits = c(8, 130), expand = c(0, 0), breaks = seq(20, 120, 20)) +
  scale_y_continuous(NULL, limits = c(-2.6, 2.6), expand = c(0, 0), breaks = -2:2) +
  theme(axis.text = element_blank())
zs <- seq(-2.6, 2.6, length.out = 400)
left <- ggplot(data.frame(z = zs, d = dnorm(zs)), aes(z, d)) +
  lapply(1:3, function(k) geom_area(data = data.frame(z = seq(zr[k] - h, zr[k] + h, length.out = 30),
         d = dnorm(seq(zr[k] - h, zr[k] + h, length.out = 30))), fill = col_att, alpha = 0.45)) +
  geom_line(colour = col_marg, linewidth = 0.5) +
  annotate("text", x = -1.9, y = 0.25, label = "equal width\n\u00b1 h = 0.178", size = 2.5,
           colour = ink, lineheight = 0.9) +
  coord_flip(xlim = c(-2.6, 2.6), expand = FALSE) + scale_y_reverse(NULL, breaks = NULL) +
  scale_x_continuous("Normal score", breaks = -2:2) +
  theme(panel.grid.major.x = element_blank())
bottom <- ggplot(data.frame(x = xb, d = dlnorm(xb, mu, sg)), aes(x / 1000, d)) +
  lapply(1:3, function(k) { s <- seq(rec$lo[k], rec$hi[k], length.out = 30)
    geom_area(data = data.frame(x = s, d = dlnorm(s, mu, sg)), fill = col_att, alpha = 0.45) }) +
  geom_line(colour = col_marg, linewidth = 0.5) +
  annotate("text", x = (rec$lo + rec$hi) / 2000 + c(3, -3, 0),
           y = dlnorm(rec$y, mu, sg) + c(7e-6, 7e-6, 6e-6),
           label = sprintf("b = %.2f", rec$b), size = 2.5, colour = ink) +
  annotate("text", x = 80, y = 2.15e-5, hjust = 0, size = 2.6, colour = ink2, lineheight = 0.9,
           label = "distribution of the original values\n(area in band: baseline b)") +
  scale_x_continuous("Income (thousands)", limits = c(8, 130), expand = c(0, 0),
                     breaks = seq(20, 120, 20)) +
  scale_y_reverse(NULL, breaks = NULL, expand = expansion(c(0.25, 0))) +
  theme(panel.grid.major.y = element_blank())
figB <- left + main + plot_spacer() + bottom +
  plot_layout(ncol = 2, widths = c(1, 4.2), heights = c(3.2, 1.25)) &
  theme(plot.margin = margin(3, 6, 1, 2))
figB <- figB + cap("Schematic. Lognormal income (median 40,000), widths in thousands.")
save_fig(figB, "B_construction", 6.2, 4.4)

## ---- Figure C: gain plane (simulation design of Section 6, kappa = 10) ----------------------
suppressPackageStartupMessages(library(synthpop))
o <- simulate_microdata(n = 1000, dep = 10, seed = 2026)
s <- syn(o, method = "cart", print.flag = FALSE, seed = 3026)$syn
r_cat <- rapid(X = o, Y = s, key_vars = setdiff(names(o), "disease_status"),
               target_var = "disease_status", model_type = "rf",
               cat_eval_method = "RCS_marginal", cat_tau = tau, seed = 1)
r_num <- rapid(X = o, Y = s, key_vars = setdiff(names(o), "income"), target_var = "income",
               model_type = "rf", num_eval_method = "band", num_band_scale = "normal",
               num_tau = tau, seed = 1)
cat("RAPID categorical", r_cat$rapid, " continuous", r_num$rapid, "\n")
plane <- function(rr, title, xmax, jit = 0, xlab, breaks = waiver(), labels = waiver()) {
  d <- data.frame(b = rr$records$b, g = rr$records$g, flag = rr$records$at_risk)
  set.seed(1); d$bj <- d$b + if (jit > 0) runif(nrow(d), -jit, jit) else 0
  bb <- seq(0, xmax, length.out = 50)
  ggplot(d, aes(bj, g)) +
    annotate("ribbon", x = bb, ymin = tau + (1 - tau) * bb, ymax = 1, fill = col_flag,
             alpha = 0.07) +
    geom_point(aes(colour = flag), size = 0.7, alpha = 0.6, stroke = 0) +
    annotate("line", x = bb, y = bb, linetype = "22", linewidth = 0.35, colour = ink2) +
    annotate("line", x = bb, y = tau + (1 - tau) * bb, linewidth = 0.55, colour = col_flag) +
    scale_colour_manual(values = c(`FALSE` = col_att, `TRUE` = col_flag), guide = "none") +
    scale_x_continuous(xlab, limits = c(0, xmax), expand = expansion(c(0.01, 0.01)),
                       breaks = breaks, labels = labels) +
    scale_y_continuous(expression("Confidence " * g[i]), limits = c(0, 1), expand = c(0.01, 0.01),
                       breaks = seq(0, 1, 0.2)) +
    labs(title = title, subtitle = sprintf("RAPID = %.2f (%d of %d records above the threshold)",
                                           rr$rapid, sum(d$flag), nrow(d)))
}
sh <- prop.table(table(o$disease_status))
pc <- plane(r_cat, "Categorical: disease status", 1, jit = 0.03,
            expression("Baseline " * b[i] * " (share of the true class)"),
            breaks = c(0, as.numeric(sh), 1),
            labels = c("0", sprintf("%s\n%.2f", names(sh), as.numeric(sh)), "1")) +
  annotate("text", x = 0.80, y = 0.905, label = "threshold: r = 0.3", size = 2.5, colour = ink,
           angle = 29, vjust = -0.4) +
  annotate("text", x = 0.84, y = 0.84, label = "no gain: g = b", size = 2.5, colour = ink2,
           angle = 39, vjust = 1.5) +
  theme(panel.grid.major.x = element_blank())
pn <- plane(r_num, "Continuous: income", 0.16, 0,
            expression("Baseline " * b[i] * " (share of original values in the band)"))
figC <- pc + pn + cap(paste("Simulated data (design of Section 6, n = 1,000, \u03ba = 10), CART",
  "synthesis, random forest attacker. One point per record; class shares jittered horizontally."),
  tag_levels = "a") & theme(plot.tag.position = c(0.02, 0.98))
save_fig(figC, "C_gain_plane", 7.2, 3.6)
cat("written to", out(), "\n")
