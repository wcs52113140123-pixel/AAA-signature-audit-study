
# joint_null.R  null corpora in which each pseudo-signature is ONE random gene set scored in all cohorts,
# so that the between-cohort correlation of random gene sets is kept (null_replication_count draws cohorts independently).
joint_null <- function(sig, genes, aud, co, B = 1000, seed = 1, NC = as.integer(Sys.getenv("NCORES", "1"))) {
  mr <- lapply(co, function(z) rowMeans(z$R))
  one <- function(s) { a <- aud[[s]]; a <- a[!is.na(a$auc) & a$informative & a$external, , drop = FALSE]; if (!nrow(a)) return(NULL)
    hs <- a$heldout; U <- Reduce(intersect, lapply(hs, function(h) rownames(co[[h]]$R)))
    M <- rowMeans(sapply(hs, function(h) mr[[h]][U])); dec <- cut(rank(M), 10, labels = FALSE); pool <- split(U, dec); br <- quantile(M, seq(0, 1, .1))
    g <- genes[[s]]; mg <- rowMeans(sapply(hs, function(h) mr[[h]][g]), na.rm = TRUE); if (length(g) == 1) mg <- mean(sapply(hs, function(h) mr[[h]][g]), na.rm = TRUE)
    d <- pmin(pmax(findInterval(mg, br, rightmost.closed = TRUE), 1), 10); d <- d[is.finite(mg)]
    set.seed(seed * 100000 + match(s, sig))
    N <- t(replicate(B, { rg <- unique(vapply(d, function(k) sample(pool[[k]], 1), "")); vapply(hs, function(h) .score_heldout(rg, co, h), 0) }))
    if (length(hs) == 1) N <- matrix(N, ncol = 1); colnames(N) <- hs
    list(null = N, q = setNames(a$null_q95, hs), auc = setNames(a$auc, hs)) }
  J <- mclapply(sig, one, mc.cores = NC, mc.preschedule = FALSE); names(J) <- sig; J[!vapply(J, is.null, TRUE)] }
joint_summary <- function(J, need = function(n) ceiling(n / 2)) {
  ex <- lapply(J, function(j) sweep(j$null, 2, j$q, ">")); n <- vapply(J, function(j) length(j$q), 0); obs <- vapply(J, function(j) sum(j$auc > j$q), 0)
  C <- vapply(ex, rowSums, numeric(nrow(ex[[1]]))); L <- rowSums(sweep(C, 2, need(n), ">=")); S <- rowSums(sweep(C, 2, n, "=="))
  out <- function(o, v) c(observed = o, expected = mean(v), lo = unname(quantile(v, .025)), hi = unname(quantile(v, .975)), P = (1 + sum(v >= o)) / (length(v) + 1))
  list(tab = rbind(lenient = out(sum(obs >= need(n)), L), strict = out(sum(obs == n), S)), rate = mean(unlist(ex)), p_sig = mapply(function(j, k) (1 + sum(rowSums(sweep(j$null, 2, j$q, ">")) >= k)) / (nrow(j$null) + 1), J, obs), counts = cbind(L, S)) }

