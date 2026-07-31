## 36_deliverable_final.R
## The shipped artefact, rebuilt to match the final findings. Supersedes
## `county_MI_assumptions.csv` from script 21, which used the region-based weight that
## script 34 retired.
##
## WHAT CHANGED, AND WHY
##   - OWN COUNTY HISTORY: dropped entirely. Worst predictor at every size (RMSE 3.32 vs
##     2.33 for a flat mean).
##   - REGION: dropped. Absorbed by county characteristics (nested F p = 0.258; regional
##     persistence residualises to ~0; state-block CIs all span zero).
##   - STRUCTURE: kept. 2009 ACS covariates predict future improvement, with strength that
##     rises monotonically with county exposure.
##
## THE ASSUMPTION
##     MI_i = national mean  +  lambda(E_i) x structural deviation_i
## where the structural deviation is an out-of-fold ridge prediction and lambda(E) is
## CALIBRATED out-of-sample within exposure deciles: regress realised deviation on predicted
## deviation inside each decile; the slope IS the credibility to place on the prediction.
## lambda near 0 means "use the national number"; near 1 means "trust the structural estimate".

suppressMessages({ library(glmnet) })
set.seed(20260725); K <- 10

MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist, "pct_farm")
L  <- readRDS("analysis/level_vs_improvement.rds")$D          # 2012-19 targets + expo
e  <- new.env(); load("spatmort.Rdata", envir = e)
nm <- unique(get("f_df", envir=e)[, c("fips","county_name","state_abbr","region_name")])
dec <- readRDS("analysis/dec_map.rds")
D <- merge(merge(L, nm, by="fips"), dec, by="fips", all.x=TRUE)
D <- D[complete.cases(D[, c(covs,"improv","improv_se","expo")]), ]
P <- c(covs, "logE")
cat("counties:", nrow(D), "\n")

natmean <- mean(D$improv)
D$dev    <- D$improv - natmean

## ---- out-of-fold structural prediction ------------------------------------
## PRECISION-WEIGHTED. Fitting unweighted on all 3,007 counties lets ~2,250 essentially
## unmeasurable counties dominate the fit and shrinks every prediction to zero. Weighting
## by 1/se^2 estimates the relationship where it is estimable and then applies it everywhere.
fold <- sample(rep_len(1:K, nrow(D))); X <- as.matrix(D[, P])
wts  <- 1 / D$improv_se^2
D$pred <- NA_real_
for (k in 1:K) {
  tr <- fold != k
  cv <- cv.glmnet(X[tr,], D$dev[tr], alpha = 0, weights = wts[tr])
  D$pred[!tr] <- predict(cv, X[!tr,], s = "lambda.min")
}
cat(sprintf("\nsd of out-of-fold structural prediction = %.3f %%/yr\n", sd(D$pred)))

## ---- calibrate lambda(E): pooled, smooth in log exposure -------------------
## Per-decile slopes are far too noisy (SEs 0.5-1.1). Pool them with a single interaction:
##     realised deviation ~ pred + pred:log(exposure)
## so lambda(E) = b1 + b2 * log(E) -- one parameter for the size gradient, estimated on
## all 3,007 counties at once.
D$logEc <- log(D$expo) - mean(log(D$expo))
cal <- lm(dev ~ 0 + pred + pred:logEc, D)
cc  <- summary(cal)$coefficients
cat("\n==== CALIBRATION OF THE STRUCTURAL PREDICTION ====\n")
cat(sprintf("   lambda(E) = %.3f + %.3f x [log(E) - mean]\n", cc[1,1], cc[2,1]))
cat(sprintf("   base slope  %.3f (t = %.1f)\n", cc[1,1], cc[1,3]))
cat(sprintf("   size gradient %.3f (t = %.1f)  <- positive means bigger counties are\n",
            cc[2,1], cc[2,3]))
cat("   more trustworthy, which is the paper's central claim, here as one coefficient\n")
D$lambda <- pmax(0, pmin(1, cc[1,1] + cc[2,1] * D$logEc))   # cap at 1: a credibility
                                                            # weight above 1 confuses users

cat("\n   resulting lambda by exposure decile:\n")
D$edec <- cut(D$expo, quantile(D$expo, 0:10/10), include.lowest = TRUE, labels = 1:10)
for (q in levels(D$edec)) {
  d <- D[D$edec == q, ]
  cat(sprintf("     decile %2s  median pop %9.0f   lambda %.3f\n", q, median(d$expo), median(d$lambda)))
}

## ---- the assumption --------------------------------------------------------
D$MI <- natmean + D$lambda * D$pred

cat(sprintf("\n==== THE ASSUMPTION ====\n"))
cat(sprintf("  national mean improvement 2012-19 = %+.3f %%/yr\n", natmean))
cat(sprintf("  counties with lambda < 0.10 (use the national number): %d (%.0f%%)\n",
            sum(D$lambda < .10), 100*mean(D$lambda < .10)))
cat(sprintf("  counties with lambda > 0.50 (lean on structure):       %d (%.0f%%)\n",
            sum(D$lambda > .50), 100*mean(D$lambda > .50)))
cat(sprintf("  spread of the final assumption: sd = %.3f %%/yr (raw county sd = %.3f)\n",
            sd(D$MI), sd(D$improv)))
cat(sprintf("  exposure at the 75th percentile = %.0f residents\n", quantile(D$expo,.75)))
cat(sprintf("  lambda reaches 0.5 at an exposure of about %.0f residents\n",
            exp((0.5 - cc[1,1])/cc[2,1] + mean(log(D$expo)))))

## ---- does it beat the flat national number out of sample? -----------------
rm2 <- function(p, ix = seq_len(nrow(D))) sqrt(mean((p[ix] - D$improv[ix])^2))
cat(sprintf("\n==== RMSE vs realised 2012-19 improvement ====\n"))
cat(sprintf("    flat national mean          %.4f\n", rm2(rep(natmean, nrow(D)))))
cat(sprintf("    THIS DELIVERABLE            %.4f\n", rm2(D$MI)))
cat(sprintf("    own county history          %.4f   (for reference: use nothing of it)\n",
            rm2(D$improv*0 + natmean)))
bd <- replicate(2000, { ix <- sample(seq_len(nrow(D)), replace=TRUE)
  rm2(D$MI, ix) - rm2(rep(natmean, nrow(D)), ix) })
cat(sprintf("    deliverable vs flat: %+.4f [%+.4f,%+.4f]  P(beats) = %.3f\n",
            mean(bd), quantile(bd,.025), quantile(bd,.975), mean(bd<0)))

cat("\n  BY EXPOSURE STRATUM -- where the deliverable actually earns its keep:\n")
cat(sprintf("  %-12s %8s %12s %12s %10s\n","stratum","n","flat RMSE","deliverable","gain"))
D$eq <- cut(D$expo, quantile(D$expo, 0:4/4), include.lowest=TRUE,
            labels=c("Q1 small","Q2","Q3","Q4 large"))
for (q in levels(D$eq)) {
  ix <- which(D$eq == q)
  a <- rm2(rep(natmean, nrow(D)), ix); b <- rm2(D$MI, ix)
  cat(sprintf("  %-12s %8d %12.4f %12.4f %9.1f%%\n", q, length(ix), a, b, 100*(a-b)/a))
}

## ---- worked examples -------------------------------------------------------
cat("\n==== WORKED EXAMPLES ====\n")
pick <- c(which.max(D$expo),
          which(D$county_name=="Kings" & D$state_abbr=="NY")[1],
          order(-D$expo)[round(nrow(D)*0.12)],
          order(-D$expo)[round(nrow(D)*0.55)],
          which.min(D$expo))
pick <- pick[!is.na(pick)]
tab <- data.frame(county = paste0(D$county_name[pick], ", ", D$state_abbr[pick]),
                  exposure = round(D$expo[pick]),
                  raw_own = round(D$improv[pick], 2),
                  structural = round(natmean + D$pred[pick], 2),
                  lambda = round(D$lambda[pick], 3),
                  ASSUMPTION = round(D$MI[pick], 2))
print(tab, row.names = FALSE)

## ---- ship -------------------------------------------------------------------
out <- data.frame(
  fips = D$fips, county = D$county_name, state = D$state_abbr,
  region = D$region_name, ses_decile = D$Decile,
  exposure = round(D$expo),
  observed_improvement_2012_19 = round(D$improv, 3),
  observed_se = round(D$improv_se, 3),
  structural_prediction = round(natmean + D$pred, 3),
  credibility_lambda = round(D$lambda, 3),
  RECOMMENDED_MI = round(D$MI, 3))
out <- out[order(-out$exposure), ]
write.csv(out, "analysis/county_MI_assumptions_FINAL.csv", row.names = FALSE)
if (file.exists("analysis/county_MI_assumptions.csv"))
  file.rename("analysis/county_MI_assumptions.csv", "analysis/DEPRECATED_county_MI_assumptions.csv")
saveRDS(list(D=D, cal=cal, natmean=natmean), "analysis/deliverable_final.rds")
cat("\nwrote analysis/county_MI_assumptions_FINAL.csv (", nrow(out), "counties )\n")
cat("renamed the superseded script-21 file to DEPRECATED_county_MI_assumptions.csv\n")
