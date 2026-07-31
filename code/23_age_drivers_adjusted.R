## 23_age_drivers_adjusted.R
## DECISIVE ROBUSTNESS TEST for the paper's spine (fig7).
##
## fig7 / script 14 reports UNIVARIATE precision-weighted associations of age-specific
## improvement with each covariate, and finds a midlife (37-52) "despair signature":
## pct_white -0.60..-0.73 and pct_prod -0.59..-0.66.
##
## But script 22 shows that in the ALL-AGE MULTIVARIABLE model pct_white REVERSES:
## univariate improvement slope -0.198 (t=-21.5) -> multivariable +0.062 (t=+2.8).
## The likely reason is composition: non-white counties are immigrant-heavy and
## fast-improving, so univariate "whiteness" is partly proxying "not immigrant-heavy".
##
## This script recomputes the age x covariate matrix BOTH ways. If the midlife signature
## is univariate-only, the spine must be restated around whatever survives adjustment.

set.seed(20260725)

e  <- new.env(); load("spatmort.Rdata", envir = e)
MO <- readRDS("analysis/acs_moe.rds")
covs <- c("pct_bach","med_income","pct_poverty","pct_lessHS","pct_white","pct_foreign",
          "pct_prod","pct_mgmt","pct_alone")
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
CV <- MO$C19[, c("fips", covs)]
for (c in covs) CV[[c]] <- z(CV[[c]])
CV <- CV[complete.cases(CV), ]

mk <- function(df) {
  d <- aggregate(freq ~ fips + year + bounded_age, df, sum); names(d)[4] <- "deaths"
  p <- aggregate(pop ~ fips + year + bounded_age, df, function(x) x[1])
  merge(d, p, by = c("fips","year","bounded_age"))
}
cells <- rbind(mk(get("f_df", envir = e)), mk(get("m_df", envir = e)))
cells <- aggregate(cbind(deaths, pop) ~ fips + year + bounded_age, cells, sum)
cells <- cells[cells$year %in% 2000:2019, ]
yrs <- 2000:2019; tc <- yrs - mean(yrs); Syy <- sum(tc^2)
meanage <- c(2,7,12,17,22,27,32,37,42,47,52,57,62,67,72,77,82,90)

age_improv <- function(a) {
  s <- cells[cells$bounded_age == a, ]
  s$logr <- log((s$deaths + 0.5) / s$pop)
  Y  <- tapply(s$logr, list(s$fips, s$year), function(x) x[1])
  c0 <- tapply(s$deaths > 0, list(s$fips, s$year), function(x) x[1])
  Y  <- Y[, as.character(yrs)]
  cover <- rowMeans(c0[, as.character(yrs)], na.rm = TRUE)
  Ym <- rowMeans(Y)
  slope <- as.numeric((Y - Ym) %*% tc) / Syy
  resid <- Y - (outer(slope, tc) + Ym)
  se <- sqrt(rowSums(resid^2) / (length(yrs) - 2) / Syy)
  data.frame(fips = as.integer(rownames(Y)), improv = -slope * 100, se = se * 100, cover = cover)
}

UNI <- MUL <- matrix(NA, length(covs), length(meanage), dimnames = list(covs, meanage))
TU  <- TM  <- UNI
COVER <- numeric(length(meanage))

for (ai in seq_along(meanage)) {
  ii <- age_improv(ai)
  COVER[ai] <- median(ii$cover)
  dd <- merge(ii, CV, by = "fips")
  dd <- dd[is.finite(dd$improv) & is.finite(dd$se) & dd$se > 0, ]
  w  <- 1 / dd$se^2
  for (cv in covs) {
    f <- tryCatch(summary(lm(improv ~ dd[[cv]], dd, weights = w))$coefficients,
                  error = function(e) NULL)
    if (!is.null(f)) { UNI[cv, ai] <- f[2,1]; TU[cv, ai] <- f[2,3] }
  }
  fm <- tryCatch(summary(lm(as.formula(paste("improv ~", paste(covs, collapse = "+"))),
                            dd, weights = w))$coefficients, error = function(e) NULL)
  if (!is.null(fm)) for (cv in covs) if (cv %in% rownames(fm)) {
    MUL[cv, ai] <- fm[cv, 1]; TM[cv, ai] <- fm[cv, 3]
  }
  cat(sprintf("age %2d done (coverage %.2f)\n", meanage[ai], COVER[ai]))
}

good <- which(COVER >= 0.6)
cat("\n==== UNIVARIATE (this is what fig7 shows) ====\n");   print(round(UNI[, good], 2))
cat("\n==== MULTIVARIABLE (all 9 covariates adjusted) ====\n"); print(round(MUL[, good], 2))

cat("\n==== VERDICT: does the midlife signature survive adjustment? ====\n")
mid <- which(meanage %in% c(37,42,47,52))
old <- which(meanage %in% c(67,72,77,82))
for (cv in covs) {
  cat(sprintf("  %-12s midlife uni %+6.2f -> mul %+6.2f (t %+5.1f) | older uni %+6.2f -> mul %+6.2f\n",
              cv, mean(UNI[cv, mid], na.rm = TRUE), mean(MUL[cv, mid], na.rm = TRUE),
              mean(TM[cv, mid], na.rm = TRUE),
              mean(UNI[cv, old], na.rm = TRUE), mean(MUL[cv, old], na.rm = TRUE)))
}

surv <- covs[sapply(covs, function(cv)
  sign(mean(UNI[cv, mid], na.rm = TRUE)) == sign(mean(MUL[cv, mid], na.rm = TRUE)) &&
  abs(mean(TM[cv, mid], na.rm = TRUE)) > 2)]
cat("\n  covariates whose MIDLIFE sign survives adjustment with |t|>2:\n    ",
    paste(surv, collapse = ", "), "\n")

## ---- redrawn fig7: univariate and adjusted, side by side -------------------
png("analysis/fig7b_age_drivers_adjusted.png", width = 1500, height = 640)
par(mfrow = c(1, 2), mar = c(4, 8, 4, 1))
for (k in 1:2) {
  M <- if (k == 1) UNI else MUL
  lim <- max(abs(c(UNI[, good], MUL[, good])), na.rm = TRUE)
  image(x = seq_along(good), y = seq_along(covs), z = t(M[, good]), axes = FALSE,
        col = colorRampPalette(c("firebrick","white","navy"))(41), zlim = c(-lim, lim),
        xlab = "Age", ylab = "")
  axis(1, at = seq_along(good), labels = meanage[good]); axis(2, at = seq_along(covs), labels = covs, las = 2)
  title(c("UNIVARIATE (as published in fig7)",
          "MULTIVARIABLE (all covariates adjusted)")[k])
  for (i in seq_along(good)) for (j in seq_along(covs))
    text(i, j, sprintf("%.2f", M[covs[j], good[i]]), cex = .65)
}
mtext("Drivers of mortality IMPROVEMENT by age  (blue = faster improvement, red = slower)",
      outer = TRUE, line = -1.5, cex = 1.1)
dev.off()

saveRDS(list(UNI = UNI, MUL = MUL, TU = TU, TM = TM, COVER = COVER, meanage = meanage, covs = covs),
        "analysis/age_drivers_adjusted.rds")
cat("\nsaved analysis/fig7b_age_drivers_adjusted.png + age_drivers_adjusted.rds\n")
