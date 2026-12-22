## Experiment Q: motivating example of Section 1.6, categorical attribute. eusilc (laeken), persons
## with employee cash income (py010n > 0, as in J_band_examples.R eusilc), synthpop CART release,
## random forest attacker trained on the release. Target: economic status (pl030), all other
## variables known. Reports the accuracy on the original records next to the majority-class rate,
## and RAPID with the mean of its fixed-model permutation null (B = 199).
suppressPackageStartupMessages({library(synthpop); library(ranger)})
here <- function(...) file.path("paper/rapid", ...)
data(eusilc, package = "laeken")
d <- subset(eusilc, !is.na(py010n) & py010n > 0, select = c(age, rb090, db040, hsize, pl030, pb220a, py010n))
d <- droplevels(na.omit(d))
for (v in c("rb090", "db040", "hsize", "pl030", "pb220a")) d[[v]] <- factor(d[[v]])
s <- syn(d, method = "cart", m = 1, seed = 2026, print.flag = FALSE)$syn
t <- "pl030"; qi <- setdiff(names(d), t); n <- nrow(d)
m <- ranger(reformulate(qi, t), data = s, num.trees = 500, probability = TRUE, seed = 1)
p <- predict(m, d)$predictions
pred <- factor(colnames(p)[max.col(p, "first")], levels = levels(d[[t]]))
gain <- function(y) {                       # normalized gain of every record for labels y
  g <- p[cbind(seq_len(n), match(as.character(y), colnames(p)))]
  b <- as.numeric(table(d[[t]])[as.character(y)]) / n
  (g - b) / (1 - b)
}
set.seed(1); nul <- replicate(199, mean(gain(sample(d[[t]])) > 0.3))
res <- data.frame(target = t, n = n, categories = nlevels(d[[t]]), accuracy = mean(pred == d[[t]]),
                  majority = max(prop.table(table(d[[t]]))), rapid = mean(gain(d[[t]]) > 0.3), null = mean(nul))
write.csv(res, here("results", "Q_eusilc_example.csv"), row.names = FALSE); print(res, digits = 3)
