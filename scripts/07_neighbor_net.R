#!/usr/bin/env Rscript
# 第3フェーズ 07: 同源セット在否行列から Jaccard 距離 → phangorn Neighbor-Net、Delta score、Q-residual。
#
# 使い方:
#   Rscript scripts/07_neighbor_net.R --tag main_seed42 [--datasets A,B,C] [--check-phangorn]
# 入力: data/derived/phase3/<tag>/matrix_<dataset>.tsv  (08 が書く。'1' 在 / '0' 不在 / '?' 欠測)
# 出力: results/phase3/<tag>/neighbornet/
#   <ds>_jaccard.tsv          Jaccard 距離行列
#   <ds>_neighbornet.nex      Neighbor-Net (phangorn::write.nexus.networx)
#   <ds>_neighbornet.png      描画
#   <ds>_taxon_scores.csv     タクソン別 Delta score / Q-residual (そのタクソンを含む全四つ組の平均)
#   summary.csv               データセット別の平均 Delta / 平均 Q-residual など
#
# 距離: 変種 i, j の両方で欠測でない列だけを使い、在の Jaccard 距離 1 - n11 / (n11 + n10 + n01)。
# 四つ組 {x,y,u,v} の3つの和 d(xy)+d(uv), d(xu)+d(yv), d(xv)+d(yu) を昇順 S1<=S2<=S3 として
#   Delta (Holland et al. 2002)     : (S3 - S2) / (S3 - S1)   (S3 == S1 のとき 0)
#   Q-residual (Gray et al. 2010)   : (S3 - S2)^2  ※距離を平均 1 に正規化してから計算
# タクソン値はそのタクソンを含む四つ組の平均、全体値は全四つ組の平均。
# --check-phangorn: 自前 Delta を Hamming 距離で計算した値が phangorn::delta.score と一致するかを
#   先頭 12 タクソンで確認する (実装の自己検査)。

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) default else args[i + 1]
}
tag <- get_arg("--tag", "main_seed42")
datasets <- strsplit(get_arg("--datasets", "A,B,C"), ",")[[1]]
check_phangorn <- "--check-phangorn" %in% args

script_dir <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))),
                       error = function(e) "scripts")
root <- normalizePath(file.path(script_dir, ".."))
der <- file.path(root, "data", "derived", "phase3", tag)
out <- file.path(root, "results", "phase3", tag, "neighbornet")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_matrix <- function(path) {
  m <- read.delim(path, colClasses = "character", check.names = FALSE, na.strings = character(0))
  rownames(m) <- m[[1]]
  as.matrix(m[, -1, drop = FALSE])
}

jaccard_dist <- function(M) {
  P <- (M == "1") * 1
  O <- (M != "?") * 1                       # 観測あり
  n11 <- P %*% t(P)                          # 両方在 (両方観測は自明)
  # i で在・j で観測不在 (j 観測あり かつ j 不在)
  A <- (M == "0") * 1
  n10 <- P %*% t(A)
  n01 <- A %*% t(P)
  den <- n11 + n10 + n01
  D <- 1 - n11 / den
  D[den == 0] <- NA
  diag(D) <- 0
  D
}

quartet_scores <- function(D) {
  n <- nrow(D)
  q <- combn(n, 4)
  d <- function(a, b) D[cbind(q[a, ], q[b, ])]
  S <- cbind(d(1, 2) + d(3, 4), d(1, 3) + d(2, 4), d(1, 4) + d(2, 3))
  S <- t(apply(S, 1, sort))
  rng <- S[, 3] - S[, 1]
  delta <- ifelse(rng > 0, (S[, 3] - S[, 2]) / rng, 0)
  list(q = q, delta = delta, S = S)
}

taxon_mean <- function(q, v, n) {
  sapply(seq_len(n), function(i) mean(v[colSums(q == i) > 0]))
}

hamming_dist <- function(M) {
  # 欠測を含まない列のみの不一致割合 (phangorn::dist.hamming の既定 exclude="none" と比較するため
  # 自己検査では欠測を含む列を除いた行列を渡す)
  n <- nrow(M)
  D <- matrix(0, n, n, dimnames = list(rownames(M), rownames(M)))
  for (i in seq_len(n)) for (j in seq_len(n)) D[i, j] <- mean(M[i, ] != M[j, ])
  D
}

summ <- list()
for (ds in datasets) {
  path <- file.path(der, sprintf("matrix_%s.tsv", ds))
  if (!file.exists(path)) {
    message("skip (no matrix): ", path)
    next
  }
  M <- read_matrix(path)
  empty <- rowSums(M != "?") == 0
  if (any(empty)) {
    message(ds, ": 観測の無いタクソンを除外: ", paste(rownames(M)[empty], collapse = ","))
    M <- M[!empty, , drop = FALSE]
  }
  D <- jaccard_dist(M)
  if (anyNA(D)) stop("共通観測列が無いタクソン対がある: ", ds)
  write.table(round(D, 6), file.path(out, sprintf("%s_jaccard.tsv", ds)), sep = "\t", quote = FALSE,
              col.names = NA)

  nn <- neighborNet(as.dist(D))
  write.nexus.networx(nn, file.path(out, sprintf("%s_neighbornet.nex", ds)))
  png(file.path(out, sprintf("%s_neighbornet.png", ds)), width = 2000, height = 2000, res = 200)
  plot(nn, type = "2D", show.tip.label = TRUE, cex = 0.55,
       main = sprintf("Neighbor-Net (Jaccard), dataset %s", ds))
  dev.off()

  qs <- quartet_scores(D)
  Dn <- D / mean(D[upper.tri(D)])
  qn <- quartet_scores(Dn)
  qres <- (qn$S[, 3] - qn$S[, 2])^2
  n <- nrow(D)
  tax <- data.frame(taxon = rownames(D),
                    delta = taxon_mean(qs$q, qs$delta, n),
                    q_residual = taxon_mean(qn$q, qres, n))
  tax <- tax[order(-tax$delta), ]
  write.csv(tax, file.path(out, sprintf("%s_taxon_scores.csv", ds)), row.names = FALSE)
  summ[[ds]] <- data.frame(dataset = ds, n_taxa = n, n_cols = ncol(M), n_quartets = ncol(qs$q),
                           mean_delta = mean(qs$delta), sd_delta = sd(qs$delta),
                           mean_q_residual = mean(qres), n_splits = length(nn$splits),
                           mean_jaccard = mean(D[upper.tri(D)]))
  message(sprintf("%s: n=%d cols=%d mean delta=%.4f mean Q=%.5f splits=%d", ds, n, ncol(M),
                  mean(qs$delta), mean(qres), length(nn$splits)))

  if (check_phangorn) {
    sub <- M[seq_len(min(12, n)), , drop = FALSE]
    sub <- sub[, colSums(sub == "?") == 0, drop = FALSE]
    pd <- phyDat(sub, type = "USER", levels = c("0", "1"))
    ref <- delta.score(pd, arg = "all")
    own <- quartet_scores(hamming_dist(sub))$delta
    ok <- isTRUE(all.equal(as.numeric(ref), as.numeric(own), tolerance = 1e-10))
    message(sprintf("phangorn delta.score check (%s, %d taxa, %d quartets): %s (max abs diff %.3g)",
                    ds, nrow(sub), length(own), if (ok) "MATCH" else "MISMATCH", max(abs(ref - own))))
    summ[[ds]]$phangorn_check <- if (ok) "match" else "mismatch"
  }
}
if (length(summ)) {
  S <- do.call(rbind, lapply(summ, function(x) x[, intersect(names(summ[[1]]), names(x))]))
  write.csv(S, file.path(out, "summary.csv"), row.names = FALSE)
  writeLines(c(R.version.string, paste("phangorn", packageVersion("phangorn")),
               paste("ape", packageVersion("ape"))), file.path(out, "versions.txt"))
}
