## 30_age_and_ml.R
## Three open questions, answered against a common yardstick.
##
##  1. AGE. All-age analysis sign-reversed the midlife signal (sec 19). Is AGE-SPECIFIC
##     improvement more predictable? Tension: midlife is where the structure is, but
##     age-specific cells have fewer deaths, so the target is noisier.
##  2. NON-LINEARITY / INTERACTIONS. Linear covariates give CV R2 ~ 0. Is that the model's
##     fault? Random forest and a GAM search the same covariates without a linearity
##     assumption; ridge/lasso handle collinearity.
##  3. WHERE SIGNAL SHOULD BE EASIEST. Restrict to the highest-reliability counties. If
##     nothing is found there, nothing is anywhere.
##
## THE YARDSTICK: every R2 is reported against that target's RELIABILITY, which is the
## maximum any model could achieve. R2 = 0.05 against a ceiling of 0.10 is half the
## available signal; against a ceiling of 0.60 it is nothing.

suppressMessages({ library(ranger); library(glmnet); library(mgcv) })
set.seed(20260725); K <- 10

MO <- readRDS("analysis/acs_moe.rds")
covs <- setdiff(MO$covlist, "pct_farm")
e <- new.env(); load("spatmort.Rdata", envir = e)
dec <- readRDS("analysis/dec_map.rds")
geo <- unique(get("f_df", envir = e)[, c("fips","region_name")])

mk <- function(df) { d <- aggregate(freq ~ fips+year+bounded_age, df, sum); names(d)[4] <- "deaths"
  p <- aggregate(pop ~ fips+year+bounded_age, df, function(x) x[1])
  merge(d, p, by = c("fips","year","bounded_age")) }
cells <- rbind(mk(get("f_df", envir=e)), mk(get("m_df", envir=e)))
cells <- aggregate(cbind(deaths,pop) ~ fips+year+bounded_age, cells, sum)
meanage <- c(2,7,12,17,22,27,32,37,42,47,52,57,62,67,72,77,82,90)

## period improvement (+SE) for one age bin over a year range
imp_age <- function(ai, yrs) {
  s <- cells[cells$bounded_age == ai & cells$year %in% yrs, ]
  s$logr <- log((s$deaths + 0.5) / s$pop)
  Y <- tapply(s$logr, list(s$fips, s$year), function(x) x[1])
  Y <- Y[, as.character(yrs), drop = FALSE]
  ok <- rowSums(is.na(Y)) == 0
  Y <- Y[ok, , drop = FALSE]
  tc <- yrs - mean(yrs); Syy <- sum(tc^2)
  Ym <- rowMeans(Y); sl <- as.numeric((Y - Ym) %*% tc) / Syy
  rs <- Y - (outer(sl, tc) + Ym)
  se <- sqrt(rowSums(rs^2) / (length(yrs) - 2) / Syy)
  data.frame(fips = as.integer(rownames(Y)), imp = -sl*100, se = se*100)
}

C09 <- MO$C09[, c("fips", covs)]
zz  <- function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)

## ---------------------------------------------------------------------------
## 1. AGE-SPECIFIC PREDICTABILITY
## ---------------------------------------------------------------------------
cat("=========== 1. IS AGE-SPECIFIC IMPROVEMENT MORE PREDICTABLE? ===========\n")
cat("   target = 2012-19 age-specific improvement, deviation from its own national mean\n")
cat("   predictors = 2009 ACS covariates.  ceiling = target reliability.\n\n")
cat(sprintf("%5s %7s %10s %10s %10s %10s\n", "age", "n", "reliab.", "R2 lin", "R2 RF", "% ceiling"))
AGE <- list()
for (ai in seq_along(meanage)) {
  B <- imp_age(ai, 2006:2011); C <- imp_age(ai, 2012:2019)
  names(B)[2:3] <- c("impB","seB"); names(C)[2:3] <- c("impC","seC")
  d <- merge(merge(B, C, by="fips"), C09, by="fips")
  d <- d[complete.cases(d) & is.finite(d$seC) & d$seC > 0, ]
  if (nrow(d) < 400) { cat(sprintf("%5d %7d   (too few)\n", meanage[ai], nrow(d))); next }
  rel <- max(0, 1 - mean(d$seC^2)/var(d$impC))
  d$y <- d$impC - mean(d$impC)
  for (c in covs) d[[c]] <- zz(d[[c]])
  fold <- sample(rep_len(1:K, nrow(d)))
  pl <- pr <- rep(NA_real_, nrow(d))
  fml <- as.formula(paste("y ~", paste(covs, collapse="+")))
  for (k in 1:K) {
    tr <- d[fold!=k, ]; te <- d[fold==k, ]
    pl[fold==k] <- predict(lm(fml, tr), te)
    rf <- ranger(fml, tr, num.trees=400, num.threads=12, min.node.size=20, verbose=FALSE)
    pr[fold==k] <- predict(rf, te)$predictions
  }
  r2 <- function(p) 1 - mean((p-d$y)^2)/mean(d$y^2)
  AGE[[as.character(meanage[ai])]] <- c(rel=rel, lin=r2(pl), rf=r2(pr), n=nrow(d))
  cat(sprintf("%5d %7d %10.3f %10.4f %10.4f %9.1f%%\n", meanage[ai], nrow(d), rel,
              r2(pl), r2(pr), 100*max(r2(pl), r2(pr))/max(rel, 1e-9)))
}

## ---------------------------------------------------------------------------
## 2. ALL-AGE: LINEAR vs RIDGE vs LASSO vs GAM vs RANDOM FOREST
## ---------------------------------------------------------------------------
cat("\n\n=========== 2. DOES A FLEXIBLE MODEL FIND WHAT LINEAR MISSED? ===========\n")
R <- readRDS("analysis/credibility_final.rds")$X
D <- merge(R, C09, by="fips"); D <- merge(D, geo, by="fips", suffixes=c("",".g"))
D <- D[complete.cases(D[, c(covs,"impB","impC","seC","expo","Decile")]), ]
for (c in covs) D[[c]] <- zz(D[[c]])
D$y <- D$impC - mean(D$impC)
D$logE <- zz(log(D$expo))
P <- c(covs, "logE")

run <- function(d, label) {
  rel <- max(0, 1 - mean(d$seC^2)/var(d$impC))
  fold <- sample(rep_len(1:K, nrow(d)))
  X <- as.matrix(d[, P]); y <- d$y
  fml <- as.formula(paste("y ~", paste(P, collapse="+")))
  gfml <- as.formula(paste("y ~", paste(sprintf("s(%s, k=5)", P), collapse="+")))
  pl <- pri <- pla <- pg <- prf <- rep(NA_real_, nrow(d))
  for (k in 1:K) {
    tr <- fold!=k; te <- fold==k
    pl[te]  <- predict(lm(fml, d[tr,]), d[te,])
    cvr <- cv.glmnet(X[tr,], y[tr], alpha=0); pri[te] <- predict(cvr, X[te,], s="lambda.min")
    cvl <- cv.glmnet(X[tr,], y[tr], alpha=1); pla[te] <- predict(cvl, X[te,], s="lambda.min")
    pg[te]  <- predict(gam(gfml, data=d[tr,]), d[te,])
    prf[te] <- predict(ranger(fml, d[tr,], num.trees=600, num.threads=12,
                              min.node.size=20, verbose=FALSE), d[te,])$predictions
  }
  r2 <- function(p) 1 - mean((p-y)^2)/mean(y^2)
  cat(sprintf("\n-- %s (n=%d, target reliability = %.3f) --\n", label, nrow(d), rel))
  for (nm in c("linear","ridge","lasso","GAM (splines)","random forest"))
    cat(sprintf("   %-16s CV R2 = %+.4f\n", nm,
        r2(list(pl,pri,pla,pg,prf)[[match(nm, c("linear","ridge","lasso","GAM (splines)","random forest"))]])))
  cat(sprintf("   %-16s        %.3f   <- ceiling any model could reach\n", "reliability", rel))
  invisible(NULL)
}
run(D, "ALL COUNTIES")

## ---------------------------------------------------------------------------
## 3. WHERE SIGNAL SHOULD BE EASIEST TO FIND
## ---------------------------------------------------------------------------
cat("\n\n=========== 3. RESTRICT TO THE HIGHEST-RELIABILITY COUNTIES ===========\n")
cat("   if there is signal anywhere, it is where the target is best measured\n")
big <- D[D$expo >= quantile(D$expo, .75), ]
run(big, "LARGEST 25% BY EXPOSURE")
top <- D[D$expo >= quantile(D$expo, .90), ]
run(top, "LARGEST 10% BY EXPOSURE")

saveRDS(AGE, "analysis/age_predictability.rds")
cat("\nsaved analysis/age_predictability.rds\n")
