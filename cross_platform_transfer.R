# Cross-platform test of a gene set for disease classification, compared with random
# (expression-matched) and housekeeping gene sets of the same size.
# Train disease centroids on one platform and classify samples from the other.
#
# Inputs: two log-expression matrices (genes x samples), one disease label per sample (same disease names on both
# platforms), the gene set to test, and a vector of housekeeping genes, e.g. genes present in both
#   Eisenberg & Levanon 2013 (https://www.tau.ac.il/~elieis/HKG/HK_genes.txt) and
#   HRT Atlas, Hounkpe et al. 2021 (MSigDB: HOUNKPE_HOUSEKEEPING_GENES).
# Each gene is scaled (nearest profile) or inverse-normal transformed (naive Bayes) within its own platform; no information is shared between platforms.

auc <- function(score, is_case) {
  r <- rank(score); n1 <- sum(is_case); n0 <- sum(!is_case)
  (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
scale_genes <- function(x) { x <- x - rowMeans(x); x / apply(x, 1, sd) }
inverse_normal <- function(x) { y <- t(apply(x, 1, function(v) qnorm((rank(v) - 3/8) / (length(v) + 1/4)))); dimnames(y) <- dimnames(x); y }

# One-vs-rest AUC for each disease. Score = correlation with each disease's average profile ("centroid"),
# or Gaussian naive Bayes posterior with equal priors ("naive_bayes")
transfer_auc <- function(train, train_labels, test, test_labels, genes, method = c("naive_bayes", "centroid")) {
  method <- match.arg(method); diseases <- sort(unique(train_labels))
  mu <- sapply(diseases, function(k) rowMeans(train[genes, train_labels == k, drop = FALSE]))
  if (method == "centroid") score <- cor(test[genes, ], mu) else {
    v  <- sapply(diseases, function(k) apply(train[genes, train_labels == k, drop = FALSE], 1, var))
    ll <- sapply(diseases, function(k) colSums(dnorm(test[genes, ], mu[, k], sqrt(v[, k]), log = TRUE)))
    ll <- ll - apply(ll, 1, max); score <- exp(ll) / rowSums(exp(ll))
  }
  sapply(diseases, function(k) auc(score[, k], test_labels == k))
}

# Compares `genes` with n_draws random and n_draws housekeeping sets of the same size
cross_platform_test <- function(expr_a, labels_a, expr_b, labels_b, genes, housekeeping, n_draws = 500, seed = 1, method = c("naive_bayes", "centroid")) {
  method <- match.arg(method); set.seed(seed)
  shared <- intersect(rownames(expr_a), rownames(expr_b)); expr_a <- expr_a[shared, ]; expr_b <- expr_b[shared, ]
  bins <- setNames(cut(rank(rank(rowMeans(expr_a)) + rank(rowMeans(expr_b))), 20, labels = FALSE), shared)
  prep <- if (method == "centroid") scale_genes else inverse_normal; a <- prep(expr_a); b <- prep(expr_b)
  genes <- intersect(genes, shared); pool <- setdiff(intersect(housekeeping, shared), genes); stopifnot(length(pool) >= length(genes))
  matched <- function() unlist(lapply(split(genes, bins[genes]), function(g) sample(setdiff(shared[bins == bins[g[1]]], genes), length(g))), use.names = FALSE)
  run <- function(g) c(mean(transfer_auc(a, labels_a, b, labels_b, g, method)), mean(transfer_auc(b, labels_b, a, labels_a, g, method)))
  obs <- run(genes); rnd <- replicate(n_draws, run(matched())); hk <- replicate(n_draws, run(sample(pool, length(genes))))
  p <- function(x) (1 + rowSums(x >= obs)) / (n_draws + 1)
  data.frame(direction = c("a_to_b", "b_to_a"), n_genes = length(genes), gene_set = obs, random_mean = rowMeans(rnd), p_vs_random = p(rnd),
             housekeeping_mean = rowMeans(hk), p_vs_housekeeping = p(hk))
}
