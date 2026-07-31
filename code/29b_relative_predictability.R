## 29b_relative_predictability.R
## CORRECTS script 29. There the "flat" benchmark used mean(impB) while the CV models were
## fit on impC, so the models silently got the target period's mean level and the benchmark
## did not. That alone produced a fake 24% RMSE gain (model 1.785 vs national ORACLE 1.783
## -- identical, i.e. all of it was the level shift).
##
## The real question, and the one actually being asked: once the common national shift is
## removed, can ANYTHING rank counties on future improvement? Work entirely in DEVIATIONS
## from the period mean. Baseline = predict zero deviation for everyone.

set.seed(20260725); K <- 10; NB <- 2000
R  <- readRDS("analysis/credibility_final.rds"); X <- R$X
MO <- readRDS("analysis/acs_moe.rds")
e  <- new.env(); load("spatmort.Rdata", envir = e); f <- get("f_df", envir = e)
X  <- merge(X, unique(f[, c("fips","state_abbr","division_name")]), by="fips", suffixes=c("",".y"))
covs <- setdiff(MO$covlist, "pct_farm")
D <- merge(X, MO$C09[, c("fips", covs)], by = "fips")
D <- D[complete.cases(D[, c(covs,"impB","impC","seB","seC","Decile","region_name","expo")]), ]
for (c in covs) D[[c]] <- (D[[c]] - mean(D[[c]])) / sd(D[[c]])

## deviations from each period's own national mean
D$yB <- D$impB - mean(D$impB)
D$yC <- D$impC - mean(D$impC)
cat("counties:", nrow(D), "   sd(deviation in C) =", round(sd(D$yC), 3), "\n\n")

rmse <- function(p) sqrt(mean((p - D$yC)^2))
base <- rmse(rep(0, nrow(D)))                       # predict "everyone at the national mean"
wt   <- 1 / D$seC^2

cat("=========== CAN ANYTHING RANK COUNTIES ON FUTURE IMPROVEMENT? ===========\n")
cat(sprintf("  baseline (everyone = national mean): RMSE %.4f\n\n", base))

fold <- sample(rep_len(1:K, nrow(D)))
cvp <- function(fml, weights = NULL) {
  p <- rep(NA_real_, nrow(D))
  for (k in 1:K) {
    tr <- which(fold != k)
    fit <- if (is.null(weights)) lm(fml, D[tr, ]) else lm(fml, D[tr, ], weights = weights[tr])
    p[fold == k] <- predict(fit, D[fold == k, ])
  }
  p
}
f_cov <- as.formula(paste("yC ~", paste(covs, collapse = "+")))
f_all <- as.formula(paste("yC ~ region_name + factor(Decile) + log(expo) +", paste(covs, collapse="+")))

cand <- list(`2009 ACS covariates (CV)`      = cvp(f_cov),
             `+ region + decile + size (CV)` = cvp(f_all),
             `own past deviation (2006-11)`  = D$yB,
             `decile mean of past deviation` = tapply(D$yB, D$Decile, mean)[as.character(D$Decile)],
             `region mean of past deviation` = tapply(D$yB, D$region_name, mean)[D$region_name])
for (nm in names(cand)[order(sapply(cand, rmse))]) {
  d <- replicate(NB, { ix <- sample(seq_len(nrow(D)), replace = TRUE)
    sqrt(mean((cand[[nm]][ix]-D$yC[ix])^2)) - sqrt(mean((0-D$yC[ix])^2)) })
  cat(sprintf("  %-32s %.4f   vs baseline %+.4f [%+.4f,%+.4f]  P(beats)=%.3f\n",
      nm, rmse(cand[[nm]]), mean(d), quantile(d,.025), quantile(d,.975), mean(d<0)))
}

cat("\n=========== HOW MUCH VARIANCE IS EVEN EXPLAINABLE? ===========\n")
cat(sprintf("  R2, covariates on FUTURE improvement deviation (in-sample) : %.3f\n",
            summary(lm(f_cov, D))$r.squared))
cat(sprintf("  R2, same but PRECISION-WEIGHTED                            : %.3f\n",
            summary(lm(f_cov, D, weights = wt))$r.squared))
cat(sprintf("  R2, covariates on the mortality LEVEL (for contrast)       : %.3f\n",
            summary(lm(as.formula(paste("level ~", paste(covs, collapse="+"))),
              merge(D, readRDS("analysis/improvement_county.rds")[,c("fips","level")], by="fips")))$r.squared))
rel <- 1 - mean(D$seC^2)/var(D$impC)
cat(sprintf("\n  reliability of the target itself: %.3f  => at most %.0f%% of its variance\n", rel, 100*rel))
cat("  is signal, so an R2 above that is impossible even with a perfect model.\n")
cat(sprintf("  R2 as a share of the explainable ceiling: %.1f%%\n",
            100*summary(lm(f_cov, D))$r.squared/rel))

cat("\n=========== AT WHAT AGGREGATION LEVEL IS THERE SIGNAL? ===========\n")
D$sizeq <- cut(D$expo, quantile(D$expo, 0:4/4), include.lowest=TRUE, labels=1:4)
GR <- list(`census region (4)`=D$region_name, `census division (9)`=D$division_name,
           `state (48)`=D$state_abbr, `SES decile (10)`=D$Decile,
           `size quartile (4)`=D$sizeq, `decile x region (40)`=paste(D$Decile,D$region_name),
           `size x region (16)`=paste(D$sizeq,D$region_name))
cat("  ORACLE = group means of the TARGET period (the ceiling at that level)\n")
cat("  REAL   = group means of the PAST period used as the predictor\n\n")
cat(sprintf("%-22s %6s %9s %9s %12s\n","grouping","n grp","REAL","ORACLE","oracle gain"))
for (nm in names(GR)) {
  g <- as.character(GR[[nm]])
  cat(sprintf("%-22s %6d %9.4f %9.4f %11.1f%%\n", nm, length(unique(g)),
      rmse(tapply(D$yB,g,mean)[g]), rmse(tapply(D$yC,g,mean)[g]),
      100*(base - rmse(tapply(D$yC,g,mean)[g]))/base))
}
cat("\n  (oracle gain = the most any predictor at that level could ever achieve)\n")
