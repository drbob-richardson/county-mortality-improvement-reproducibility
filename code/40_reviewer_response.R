## 40_reviewer_response.R -- robustness analyses added during manuscript review.
## A. Predictor ablation: socioeconomic variables versus population alone.
## B. Temporal backtest: fit 2006-11 and apply unchanged to 2012-19.
## C. State-grouped CV: hold out complete states.
## D. Model excluding race, ethnicity, and foreign-born share.
## E. Equal-weight, exposure-weighted, and aggregate national baselines.
## F. State-block intervals at selected exposure thresholds.
## G. Optimally calibrated prior-county history.
##
## Source boundary: this script needs the source-dependent intermediate RDS objects
## generated earlier in the pipeline and authorized `spatmort.Rdata`.

suppressMessages(library(glmnet))
set.seed(20260725)

MO <- readRDS("analysis/acs_moe.rds")
covs <- setdiff(MO$covlist, "pct_farm")
L <- readRDS("analysis/level_vs_improvement.rds")$D
AC <- readRDS("analysis/adaptive_credibility.rds")
e <- new.env()
load("spatmort.Rdata", envir = e)
f <- get("f_df", envir = e)
geo <- unique(f[, c("fips", "state_abbr")])
D <- merge(merge(L, geo, by = "fips"),
           AC[, c("fips", "impA", "seA", "impB", "seB")], by = "fips")
D <- D[complete.cases(D[, c(covs, "improv", "improv_se", "impB", "seB",
                            "expo", "state_abbr")]), ]
zz <- function(v) (v - mean(v)) / sd(v)
for (c in covs) D[[c]] <- zz(D[[c]])
D$logE <- zz(log(D$expo))
PROT <- c("pct_white", "pct_black", "pct_hisp", "pct_foreign")
SES <- covs
cat("counties:", nrow(D), " states:", length(unique(D$state_abbr)), "\n\n")

cvr2 <- function(d, preds, y, folds) {
  if (length(preds) == 0) return(0)
  X <- as.matrix(d[, preds, drop = FALSE])
  p <- rep(NA_real_, nrow(d))
  for (k in unique(folds)) {
    tr <- folds != k
    if (length(preds) == 1) {
      fit <- lm(y[tr] ~ X[tr, 1])
      p[!tr] <- coef(fit)[1] + coef(fit)[2] * X[!tr, 1]
    } else {
      cv <- cv.glmnet(X[tr, ], y[tr], alpha = 0)
      p[!tr] <- predict(cv, X[!tr, ], s = "lambda.min")
    }
  }
  1 - mean((p - y)^2) / mean(y^2)
}
cvr2_weighted <- function(d, preds, y, folds, case_weights) {
  X <- as.matrix(d[, preds, drop = FALSE])
  p <- rep(NA_real_, nrow(d))
  active <- case_weights > 0
  for (k in sort(unique(folds[active]))) {
    tr <- active & folds != k
    te <- active & folds == k
    cv <- cv.glmnet(
      X[tr, , drop = FALSE],
      y[tr],
      alpha = 0,
      weights = case_weights[tr],
      nfolds = 5
    )
    p[te] <- as.numeric(predict(
      cv,
      X[te, , drop = FALSE],
      s = "lambda.min"
    ))
  }
  ok <- active & is.finite(p)
  1 - sum(case_weights[ok] * (p[ok] - y[ok])^2) /
    sum(case_weights[ok] * y[ok]^2)
}
mkfold <- function(d, K = 10) sample(rep_len(1:K, nrow(d)))
mkgroup <- function(d, K = 10) {
  st <- unique(d$state_abbr)
  a <- setNames(sample(rep_len(1:K, length(st))), st)
  a[d$state_abbr]
}

cat("=========== A. SOCIOECONOMIC VARIABLES OR POPULATION? ===========\n")
cat(sprintf("%-14s %7s %10s %10s %10s %10s\n",
            "sample", "n", "pop only", "SES only", "SES+pop", "SES gain"))
for (q in c(0, .75, .90, .95)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  y <- d$improv - mean(d$improv)
  fo <- mkfold(d)
  a <- cvr2(d, "logE", y, fo)
  b <- cvr2(d, SES, y, fo)
  c3 <- cvr2(d, c(SES, "logE"), y, fo)
  cat(sprintf("%-14s %7d %10.4f %10.4f %10.4f %10.4f\n",
              ifelse(q == 0, "all", sprintf("top %.0f%%", 100 * (1 - q))),
              nrow(d), a, b, c3, c3 - a))
}

cat("\n=========== B. TEMPORAL TRANSFER ===========\n")
cat(sprintf("%-14s %7s %14s %14s %12s\n",
            "sample", "n", "same-period R2", "TEMPORAL R2", "retained"))
for (q in c(0, .75, .90)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  yB <- d$impB - mean(d$impB)
  yC <- d$improv - mean(d$improv)
  fo <- mkfold(d)
  same <- cvr2(d, c(SES, "logE"), yC, fo)
  X <- as.matrix(d[, c(SES, "logE")])
  fitB <- cv.glmnet(X, yB, alpha = 0, weights = 1 / d$seB^2)
  pC <- as.numeric(predict(fitB, X, s = "lambda.min"))
  temporal <- 1 - mean((pC - yC)^2) / mean(yC^2)
  cat(sprintf("%-14s %7d %14.4f %14.4f %11.0f%%\n",
              ifelse(q == 0, "all", sprintf("top %.0f%%", 100 * (1 - q))),
              nrow(d), same, temporal,
              100 * max(0, temporal) / max(same, 1e-9)))
}

cat("\n=========== C. RANDOM VERSUS STATE-GROUPED FOLDS ===========\n")
cat(sprintf("%-14s %7s %14s %16s\n",
            "sample", "n", "random folds", "STATE-GROUPED"))
for (q in c(0, .75, .90)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  y <- d$improv - mean(d$improv)
  r <- cvr2(d, c(SES, "logE"), y, mkfold(d))
  g <- cvr2(d, c(SES, "logE"), y, mkgroup(d))
  cat(sprintf("%-14s %7d %14.4f %16.4f\n",
              ifelse(q == 0, "all", sprintf("top %.0f%%", 100 * (1 - q))),
              nrow(d), r, g))
}

cat("\n=========== D. MODEL EXCLUDING PROTECTED CHARACTERISTICS ===========\n")
NOPROT <- setdiff(SES, PROT)
cat(sprintf("%-14s %7s %14s %16s %10s\n",
            "sample", "n", "full model", "without protected", "cost"))
for (q in c(0, .75, .90)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  y <- d$improv - mean(d$improv)
  fo <- mkfold(d)
  a <- cvr2(d, c(SES, "logE"), y, fo)
  b <- cvr2(d, c(NOPROT, "logE"), y, fo)
  cat(sprintf("%-14s %7d %14.4f %16.4f %9.0f%%\n",
              ifelse(q == 0, "all", sprintf("top %.0f%%", 100 * (1 - q))),
              nrow(d), a, b, 100 * (a - b) / max(a, 1e-9)))
}

cat("\n=========== E. BASELINE DEFINITIONS ===========\n")
cat(sprintf("equal-weight mean of county slopes      %+.3f %%/yr\n", mean(D$improv)))
cat(sprintf("exposure-weighted mean of county slopes %+.3f %%/yr\n",
            weighted.mean(D$improv, D$expo)))
cells <- aggregate(cbind(freq, pop) ~ year + bounded_age, rbind(
  get("f_df", envir = e)[, c("year", "bounded_age", "freq", "pop")],
  get("m_df", envir = e)[, c("year", "bounded_age", "freq", "pop")]), sum)
cells <- cells[cells$year %in% 2012:2019, ]
std <- tapply(cells$pop, cells$bounded_age, sum)
sw <- std / sum(std)
nat <- tapply(seq_len(nrow(cells)), cells$year, function(ix) {
  s <- cells[ix, ]
  sum(sw[as.character(s$bounded_age)] * s$freq / s$pop) * 1000
})
agg <- -coef(lm(log(as.numeric(nat)) ~ as.integer(names(nat))))[2] * 100
cat(sprintf("slope of aggregate national rate        %+.3f %%/yr\n", agg))

cat("\n=========== F. STATE-BLOCK INTERVALS ===========\n")
cat(sprintf("%-14s %7s %10s %22s\n", "sample", "n", "R2", "state-block 95% CI"))
for (q in c(0, .75, .90, .95)) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  y <- d$improv - mean(d$improv)
  pt <- cvr2(d, c(SES, "logE"), y, mkfold(d))
  sample_states <- unique(d$state_abbr)
  bs <- replicate(200, {
    sampled <- sample(
      sample_states,
      length(sample_states),
      replace = TRUE
    )
    multiplicity <- table(factor(sampled, levels = sample_states))
    case_weights <- as.numeric(
      multiplicity[match(d$state_abbr, sample_states)]
    )
    active <- which(case_weights > 0)
    if (length(active) < 120) return(NA_real_)
    yy <- d$improv - weighted.mean(d$improv, case_weights)
    folds <- rep(NA_integer_, nrow(d))
    folds[active] <- sample(rep_len(1:5, length(active)))
    tryCatch(
      cvr2_weighted(
        d,
        c(SES, "logE"),
        yy,
        folds,
        case_weights
      ),
      error = function(e) NA_real_
    )
  })
  bs <- bs[is.finite(bs)]
  cat(sprintf("%-14s %7d %10.3f      [%6.3f, %6.3f]\n",
              ifelse(q == 0, "all", sprintf("top %.0f%%", 100 * (1 - q))),
              nrow(d), pt, quantile(bs, .025), quantile(bs, .975)))
}

cat("\n=========== G. OPTIMALLY CALIBRATED HISTORY ===========\n")
tau2 <- max(0, var(D$impB) - mean(D$seB^2))
Z <- tau2 / (tau2 + D$seB^2)
mC <- mean(D$improv)
mB <- mean(D$impB)
cal <- coef(lm(I(D$improv - mC) ~ 0 + I(D$impB - mB)))[1]
rm <- function(p) sqrt(mean((p - D$improv)^2))
cat(sprintf("flat all-county mean                %.4f\n", rm(rep(mC, nrow(D)))))
cat(sprintf("raw prior slope                     %.4f\n", rm(D$impB - mB + mC)))
cat(sprintf("exposure-shrunk prior slope         %.4f\n", rm(mC + Z * (D$impB - mB))))
cat(sprintf("optimally calibrated prior slope    %.4f (weight %.3f)\n",
            rm(mC + cal * (D$impB - mB)), cal))
