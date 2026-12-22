## Experiment N: checks for Section 5.2 (income, full scenario, tau = 0.3, split of A1_prepare.R).
## (1) attacker who first looks up released records with the same quasi-identifiers, (2) area under the
## ROC curve of the random forest attacker on the held-out records, (3) Delta by true class for CART.
## Run after Experiment A (steps 1 and 2) and after H_delta_cv.R 20 - base.
source("paper/rapid/common.R")
suppressPackageStartupMessages(library(ranger))
out <- here("results"); dat <- here("data", "A")
rd <- function(f) read.csv(f, stringsAsFactors = TRUE)
train <- rd(here("data", "A", "train.csv")); hold <- rd(here("data", "A", "holdout.csv"))
align <- function(s) { for (v in names(train)) if (is.factor(train[[v]]))
  s[[v]] <- factor(as.character(s[[v]]), levels = levels(train[[v]])); s[names(train)] }
hold <- align(hold); qi <- setdiff(names(train), "income"); pos <- levels(train$income)[2]
prob <- function(s, d) predict(ranger(income ~ ., s, num.trees = 500, probability = TRUE, seed = 1, num.threads = 4), d, num.threads = 4)$predictions[, pos]
key <- function(d) do.call(paste, c(d[qi], sep = "|"))
ev <- function(p, d, tau = 0.3) { y <- d$income == pos; b <- mean(y)
  up <- (p - b) / (1 - b) > tau; lo <- ((1 - p) - (1 - b)) / b > tau; r <- rank(p); n1 <- sum(y)
  c(rapid = mean(ifelse(y, up, lo)), null = b * mean(up) + (1 - b) * mean(lo), acc = mean((p > 0.5) == y),
    auc = (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * sum(!y))) }

f <- list.files(dat, "^syn_.*_[0-9]+\\.csv$", full.names = TRUE)
res <- do.call(rbind, lapply(f, function(x) { s <- align(rd(x)); nm <- sub("^syn_(.*)\\.csv$", "\\1", basename(x))
  look <- tapply(s$income == pos, key(s), mean)
  do.call(rbind, lapply(c("train", "held-out"), function(w) { d <- if (w == "train") train else hold
    p <- prob(s, d); q <- as.numeric(look[key(d)]); m <- !is.na(q); q[!m] <- p[!m]
    data.frame(release = nm, scheme = sub("_[0-9]+$", "", nm), on = w, attacker = c("forest", "lookup"), matched = mean(m), rbind(ev(p, d), ev(q, d)), row.names = NULL)
  })) }))
tab <- aggregate(cbind(matched, rapid, null, acc, auc) ~ scheme + on + attacker, res, mean)
cat("records with unique quasi-identifiers in the training half:", mean(!key(train) %in% key(train)[duplicated(key(train))]), "\n")
h <- readRDS(here("results", "H_delta_cv_r20.rds")); adult <- load_adult()
cls <- do.call(rbind, lapply(h, function(x) { r <- x$cv$records; d <- r$flag_in - r$flag_out
  data.frame(release = x$release, t(tapply(d, adult$income[r$id], mean)), check.names = FALSE) }))
saveRDS(list(releases = res, delta_by_class = cls), file.path(out, "N_adult_checks.rds"))
write.csv(tab, file.path(out, "N_adult_checks.csv"), row.names = FALSE)
options(width = 150); print(tab, digits = 3); print(cls, digits = 3)
