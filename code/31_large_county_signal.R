## 31_large_county_signal.R
## Script 30 sec 3 suggested something that reverses the negative conclusion: in the
## largest counties, 2009 covariates predict 2012-19 improvement with CV R2 ~ 0.20-0.43.
## Before believing it, remove the artefact and verify properly.
##
## ARTEFACT REMOVED: script 30 centred y on the ALL-COUNTY mean and then subsetted, so a
## model could earn R2 just by predicting the subset's own constant (0.0004 at p75 --
## negligible, but 0.0867 at p90 -- material). Everything here is centred WITHIN subset.
##
## CHECKS: (a) honest CV R2 within subset; (b) RMSE vs the within-subset flat mean with
## paired bootstrap; (c) replication on the A->B transition; (d) R2 as a continuous
## function of the exposure threshold; (e) which covariates carry it.

suppressMessages({ library(ranger); library(glmnet) })
set.seed(20260725); K <- 10; NB <- 2000

MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist, "pct_farm")
R  <- readRDS("analysis/credibility_final.rds")$X
D  <- merge(R, MO$C09[, c("fips", covs)], by = "fips")
D  <- D[complete.cases(D[, c(covs,"impA","impB","impC","seA","seB","seC","expo")]), ]
zz <- function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)
for (c in covs) D[[c]] <- zz(D[[c]])
D$logE <- zz(log(D$expo))
P <- c(covs, "logE")
fml <- as.formula(paste("y ~", paste(P, collapse = "+")))

## honest evaluation: y centred within the subset, baseline = the subset's own mean
evaluate <- function(d, tgt, setag, label, quiet = FALSE) {
  d$y   <- d[[tgt]] - mean(d[[tgt]])
  rel   <- max(0, 1 - mean(d[[setag]]^2) / var(d[[tgt]]))
  fold  <- sample(rep_len(1:K, nrow(d)))
  X <- as.matrix(d[, P])
  pl <- pri <- prf <- rep(NA_real_, nrow(d))
  for (k in 1:K) {
    tr <- fold != k; te <- fold == k
    pl[te]  <- predict(lm(fml, d[tr, ]), d[te, ])
    cvr <- cv.glmnet(X[tr, ], d$y[tr], alpha = 0)
    pri[te] <- predict(cvr, X[te, ], s = "lambda.min")
    prf[te] <- predict(ranger(fml, d[tr, ], num.trees = 600, num.threads = 12,
                              min.node.size = 20, verbose = FALSE), d[te, ])$predictions
  }
  r2 <- function(p) 1 - mean((p - d$y)^2) / mean(d$y^2)
  if (!quiet) {
    cat(sprintf("\n-- %s  (n = %d, reliability = %.3f) --\n", label, nrow(d), rel))
    cat(sprintf("   %-14s CV R2 = %+.4f   (%.0f%% of the %.3f ceiling)\n",
                "linear", r2(pl), 100*r2(pl)/rel, rel))
    cat(sprintf("   %-14s CV R2 = %+.4f\n", "ridge", r2(pri)))
    cat(sprintf("   %-14s CV R2 = %+.4f\n", "random forest", r2(prf)))
    bd <- replicate(NB, { ix <- sample(seq_len(nrow(d)), replace = TRUE)
      sqrt(mean((pri[ix]-d$y[ix])^2)) - sqrt(mean((0-d$y[ix])^2)) })
    cat(sprintf("   ridge vs subset flat mean: %+.4f [%+.4f,%+.4f]  P(beats) = %.3f\n",
                mean(bd), quantile(bd,.025), quantile(bd,.975), mean(bd < 0)))
  }
  c(n = nrow(d), rel = rel, lin = r2(pl), ridge = r2(pri), rf = r2(prf))
}

cat("=========== A. HONEST RE-TEST, CENTRED WITHIN SUBSET ===========\n")
cat("   target = 2012-19 improvement; predictors = 2009 ACS + log exposure\n")
for (q in c(0, .50, .75, .90)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  evaluate(d, "impC", "seC", sprintf("exposure >= p%02.0f", 100*q))
}

cat("\n\n=========== B. REPLICATION ON A DIFFERENT TRANSITION ===========\n")
cat("   same design, but target = 2006-11 improvement (predictors still 2009 ACS).\n")
cat("   NOTE: 2009 sits inside that window, so treat this as a consistency check,\n")
cat("   not a clean forecast.\n")
for (q in c(0, .75, .90)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  evaluate(d, "impB", "seB", sprintf("exposure >= p%02.0f", 100*q))
}

cat("\n\n=========== C. R2 AS A CONTINUOUS FUNCTION OF THE EXPOSURE THRESHOLD ===========\n")
cat(sprintf("%10s %7s %10s %10s %10s\n", "threshold", "n", "reliab.", "ridge R2", "% ceiling"))
CURVE <- do.call(rbind, lapply(c(0,.25,.4,.5,.6,.7,.75,.8,.85,.9,.95), function(q) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  if (nrow(d) < 150) return(NULL)
  v <- evaluate(d, "impC", "seC", "", quiet = TRUE)
  cat(sprintf("p%-9.0f %7d %10.3f %10.4f %9.0f%%\n", 100*q, v["n"], v["rel"],
              v["ridge"], 100*v["ridge"]/v["rel"]))
  data.frame(q = q, t(v))
}))

cat("\n\n=========== D. WHAT CARRIES THE SIGNAL IN LARGE COUNTIES? ===========\n")
big <- D[D$expo >= quantile(D$expo, .75), ]
big$y <- big$impC - mean(big$impC)
m <- lm(fml, big)
co <- summary(m)$coefficients
co <- co[rownames(co) != "(Intercept)", , drop = FALSE]
co <- co[order(-abs(co[, 3])), , drop = FALSE]
cat(sprintf("  multivariable R2 (in-sample) = %.3f,  n = %d\n\n", summary(m)$r.squared, nrow(big)))
cat(sprintf("  %-14s %10s %8s\n", "covariate", "beta", "t"))
for (i in 1:min(10, nrow(co)))
  cat(sprintf("  %-14s %+10.4f %8.1f\n", rownames(co)[i], co[i,1], co[i,3]))

saveRDS(list(curve = CURVE, big_model = m), "analysis/large_county_signal.rds")
cat("\nsaved analysis/large_county_signal.rds\n")
