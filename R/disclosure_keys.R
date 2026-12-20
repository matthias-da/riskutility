# SPDX-FileCopyrightText: 2024-2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

# Rank tuples jointly: a separator inside a value must not join different keys.
.disclosure_keys <- function(X, Y, vars) {
  key <- rbind(as.data.frame(X)[vars], as.data.frame(Y)[vars])
  id <- data.table::frankv(key, ties.method = "dense")
  i <- seq_len(nrow(X))
  list(x = id[i], y = id[-i])
}

# A key determines the target iff it has exactly one distinct key/target pair.
.homogeneous_keys <- function(key, pair) {
  tabulate(key[!duplicated(pair)], nbins = max(key)) == 1L
}
