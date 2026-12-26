## U_design_figure.R -- schematic of the two comparisons of training and held-out records
## (Section 5.2, Figure 6). No data are used.
##   (a) Delta: RAPID on training minus held-out records, same release and same attacker
##   (b) adjusted difference: record-specific baseline b from 10-fold cross-validation on the
##       original training half (script T_covariate_delta.R), then linear regression of g
## Usage (from repo root): Rscript paper/rapid/U_design_figure.R
## Output: paper/rapid/results/plot_delta_design.pdf
out <- "paper/rapid/results/plot_delta_design.pdf"
tr <- "#2a78d6"; trl <- "#d9e7f8"; ho <- "#d9622b"; hol <- "#fae3d8"; ink <- "grey15"; ink2 <- "grey40"
cairo_pdf(out, width = 6.3, height = 3.75, family = "Helvetica")
par(mar = c(0, 0, 0, 0), lend = 1); plot.new(); plot.window(c(0, 126), c(0, 75), xaxs = "i", yaxs = "i")
box <- function(x, y, w, h, lab, border = ink2, fill = "white", col = ink, cex = 0.62, lty = 1, dy = 2.6) {
  rect(x, y, x + w, y + h, border = border, col = fill, lwd = 1.1, lty = lty)
  n <- length(lab); for (k in seq_len(n)) text(x + w / 2, y + h / 2 + (n - 1) * dy / 2 - (k - 1) * dy, lab[[k]], cex = cex, col = col)
}
arr <- function(x0, y0, x1, y1, col = ink2, lty = 1) {
  segments(x0, y0, x1, y1, col = col, lwd = 1.1, lty = lty); a <- atan2(y1 - y0, x1 - x0); k <- 1.5
  polygon(x1 - c(0, k * cos(a + .4), k * cos(a - .4)), y1 - c(0, k * sin(a + .4), k * sin(a - .4)), col = col, border = col)
}
note <- function(x, y, lab, col = ink2, cex = 0.56, adj = 0.5, font = 1) text(x, y, lab, cex = cex, col = col, adj = c(adj, 0.5), font = font)

## ---- (a) ------------------------------------------------------------------------------------
note(1, 72.5, expression(bold("(a)  Participation-dependent component ") * bold(Delta)), ink, 0.68, 0)
box(1, 58, 20, 9, list("Training half"), tr, trl)
box(1, 43, 20, 9, list("Held-out half"), ho, hol)
arr(21.5, 62.5, 29.5, 62.5, tr); box(30, 58, 17, 9, list("Synthesizer"))
arr(47.5, 62.5, 55.5, 62.5);     box(56, 58, 14, 9, list("Release"))
arr(70.5, 62.5, 78.5, 62.5);     box(79, 58, 17, 9, list("Attacker", expression("confidence " * italic(g)[i])))
arr(96.5, 62.5, 104.5, 62.5, tr); box(105, 58, 20, 9, list("RAPID on", "training records"), tr, trl)
arr(87.5, 57.5, 104.5, 49, ho);  box(105, 43, 20, 9, list("RAPID on", "held-out records"), ho, hol)
arr(21.5, 46, 104.5, 46, ho, 2); note(50, 48, "scored by the attacker, never seen by the synthesizer", ho)
note(116, 55, expression(Delta == "difference"), ink, 0.66)

segments(1, 38.5, 125, 38.5, col = "grey85", lwd = 0.8)
## ---- (b) ------------------------------------------------------------------------------------
note(1, 35, expression(bold("(b)  Record-specific baseline and adjusted difference")), ink, 0.68, 0)
x <- 1 + 0:9 * 3.3; f <- 4
rect(x, 19, x + 3, 28, col = ifelse(1:10 == f, "white", trl), border = NA)
rect(x[-f], 19, x[-f] + 3, 28, border = tr, lwd = 1); rect(x[f], 19, x[f] + 3, 28, border = ink2, lwd = 1, lty = 2)
text(x[f] + 1.5, 23.5, expression(italic(i)), cex = 0.7, col = ink)
note(17.3, 30.3, "original training half, ten folds", tr)
note(17.3, 16.6, expression("fold of record " * italic(i) * " left out"))
arr(34.5, 23.5, 42.5, 23.5, tr); box(43, 19, 20, 9, list("Random forest", expression("without the fold of " * italic(i))), cex = 0.58)
arr(63.5, 23.5, 71.5, 23.5);     box(72, 19, 18, 9, list("Baseline", expression(italic(b)[i]^{(-italic(i))})), dy = 3.4)
box(1, 4, 33, 7, list("Held-out half"), ho, hol)
segments(34.5, 7.5, 53, 7.5, col = ho, lwd = 1.1); arr(53, 7.5, 53, 18.5, ho)
note(55, 10.5, "each record scored by", ho, adj = 0); note(55, 7.7, "one of the ten forests", ho, adj = 0)
arr(90.5, 23.5, 97.5, 23.5);     box(98, 17, 27, 13, list("Linear regression", expression("of " * italic(g)[i] * " on " * italic(b)[i]^{(-italic(i))} * " and"), "training indicator"), cex = 0.58, dy = 3.5)
arr(111.5, 16.5, 111.5, 11.6);  box(98, 3.5, 27, 7.5, list("Adjusted difference =", "coefficient of the indicator"), ink, cex = 0.58)
note(110, 32.6, expression(italic(g)[i] * " from (a)")); arr(120, 34.5, 120, 30.6)
invisible(dev.off())
