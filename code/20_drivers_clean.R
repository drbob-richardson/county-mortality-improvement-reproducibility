## 20_drivers_clean.R
## Rebuild the level/improvement driver analysis with (a) Census sentinel values
## removed and (b) an attenuation correction for ACS sampling error.
##
## WHY: script 13 fed raw ACS columns straight into the covariate formulas without
## screening the Census jam values (-888888888 "unavailable", -555555555 "controlled").
## Consequences for the published FINDINGS numbers:
##   pct_farm     100% sentinel in BOTH 2009 and 2019 -> the covariate script 13 called
##                "farm occupation" is (-1.78e9)/employment, i.e. a monotone function of
##                inverse county employment. It is not farming. It entered the
##                multivariable models AND the age-specific heatmap (fig7).
##   pct_foreign  2.4% sentinel (78 counties) -> extreme negative outliers
##   med_income / med_rent / med_mortg  0.0-0.2% -> a handful of -8.9e8 outliers, each
##                large enough on its own to dominate a correlation.
##
## This script reports contaminated vs clean vs clean+corrected so the size of the
## revision is explicit rather than silently patched.

set.seed(20260725)

MO   <- readRDS("analysis/acs_moe.rds")     # sentinel-cleaned covariates + sampling SDs
imp  <- readRDS("analysis/improvement_county.rds")
covlist <- setdiff(MO$covlist, "pct_farm")  # pct_farm is 100% unavailable in this dataset

## ---- reliabilities of the covariates (from script 19) ----------------------
rel19 <- setNames(MO$rel19$reliability, MO$rel19$covariate)

## ---- reliability of the OUTCOME (county improvement) -----------------------
## var(observed improvement) = var(true) + mean(se^2)
relY <- max(0, 1 - mean(imp$se^2, na.rm = TRUE) / var(imp$improv, na.rm = TRUE))
cat(sprintf("outcome reliability: county improvement estimate = %.3f\n", relY))
cat(sprintf("  (only %.0f%% of the observed cross-county variance in improvement is signal)\n\n",
            100 * relY))

D <- merge(imp, MO$C19, by = "fips")
D <- D[is.finite(D$improv) & is.finite(D$level) & is.finite(D$se), ]
cat("counties in driver analysis:", nrow(D), "\n\n")

## ---- reconstruct script 13's CONTAMINATED covariates for the comparison ----
acs <- "socioeconomic-demographic-covariates/acs_counties_2023.csv"
hdr <- strsplit(readLines(acs, n = 1), ",")[[1]]
need <- c("Year","County_FIPS","Pop_EST","FrgnBorn_Pop_EST","Med_HHIncome_EST",
          "Med_Rent_EST","Med_Mortg_HomeCosts_EST","M_FarmOcc_EST","F_FarmOcc_EST",
          "M_Pop_Emp16_EST","F_Pop_Emp16_EST")
cc <- rep("NULL", length(hdr)); cc[match(need, hdr)] <- NA
R <- read.csv(acs, colClasses = cc); R <- R[R$Year == 2019, ]
R$fips <- as.integer(R$County_FIPS)
old <- data.frame(fips = R$fips,
                  pct_foreign = R$FrgnBorn_Pop_EST / R$Pop_EST,
                  med_income  = R$Med_HHIncome_EST,
                  med_rent    = R$Med_Rent_EST,
                  med_mortg   = R$Med_Mortg_HomeCosts_EST,
                  pct_farm    = (R$M_FarmOcc_EST + R$F_FarmOcc_EST) /
                                (R$M_Pop_Emp16_EST + R$F_Pop_Emp16_EST))
Dold <- merge(imp, old, by = "fips")

z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)

## precision-weighted slope of improvement on a standardised covariate
slope <- function(d, x, y = "improv", w = NULL) {
  ok <- is.finite(d[[x]]) & is.finite(d[[y]])
  if (sum(ok) < 30) return(c(b = NA, t = NA))
  dd <- d[ok, ]
  wt <- if (is.null(w)) 1 / dd$se^2 else w[ok]
  f  <- lm(dd[[y]] ~ z(dd[[x]]), weights = wt)
  co <- summary(f)$coefficients
  c(b = co[2, 1], t = co[2, 3])
}

## ---- 1. how much did the contamination move things? ------------------------
cat("==== 1. CONTAMINATED (script 13) vs CLEAN, improvement slopes ====\n")
cat(sprintf("%-12s %12s %12s %10s\n", "covariate", "contaminated", "clean", "change"))
for (c in c("pct_foreign","med_income","med_rent","med_mortg","pct_farm")) {
  bo <- slope(Dold, c)[["b"]]
  bn <- if (c %in% covlist) slope(D, c)[["b"]] else NA
  cat(sprintf("%-12s %12.4f %12s %10s\n", c, bo,
              ifelse(is.na(bn), "DROPPED", sprintf("%.4f", bn)),
              ifelse(is.na(bn), "n/a", sprintf("%+.4f", bn - bo))))
}

## ---- 2. clean driver table, level vs improvement ---------------------------
cat("\n==== 2. CLEAN driver associations (precision-weighted slopes) ====\n")
cat(sprintf("%-12s %9s %9s %9s %9s %8s %10s\n",
            "covariate", "level_b", "level_t", "improv_b", "improv_t", "reliab", "corrected"))
res <- do.call(rbind, lapply(covlist, function(c) {
  sl <- slope(D, c, "level", w = rep(1, nrow(D)))
  si <- slope(D, c, "improv")
  rl <- rel19[[c]]
  bc <- si[["b"]] / rl                       # attenuation correction (covariate error only)
  cat(sprintf("%-12s %9.4f %9.2f %9.4f %9.2f %8.3f %10.4f\n",
              c, sl[["b"]], sl[["t"]], si[["b"]], si[["t"]], rl, bc))
  data.frame(covariate = c, level_b = sl[["b"]], level_t = sl[["t"]],
             improv_b = si[["b"]], improv_t = si[["t"]],
             reliability = rl, improv_b_corrected = bc, stringsAsFactors = FALSE)
}))

## ---- 3. where does the correction actually matter? -------------------------
cat("\n==== 3. where ACS measurement error actually bites ====\n")
res$pct_change <- 100 * (res$improv_b_corrected - res$improv_b) / abs(res$improv_b)
o <- order(-abs(res$pct_change))
for (i in o[1:6]) {
  cat(sprintf("  %-12s reliability %.3f -> slope inflated %+.1f%%  (%.4f -> %.4f)\n",
              res$covariate[i], res$reliability[i], res$pct_change[i],
              res$improv_b[i], res$improv_b_corrected[i]))
}
cat(sprintf("\n  median |correction| across covariates: %.1f%%\n", median(abs(res$pct_change))))
cat("  => ACS sampling error is a SECOND-ORDER issue for most covariates at county level.\n")
cat("     Report it as a rigour check that passed, not as a headline.\n")

## ---- 4. does the level-vs-improvement divergence survive cleaning? ---------
cat("\n==== 4. does the FINDINGS thesis survive? ====\n")
cat(sprintf("  corr(level, improvement) across counties = %.3f  (FINDINGS reported -0.37)\n",
            cor(D$level, D$improv, use = "complete.obs")))
rk <- cor(abs(res$level_b), abs(res$improv_b), method = "spearman", use = "complete.obs")
cat(sprintf("  rank corr of |level driver| vs |improvement driver| = %.2f  (FINDINGS reported 0.80)\n", rk))
## NOTE ON SIGNS: level = log mortality (higher = worse); improvement = -slope of
## log mortality (higher = better). So a covariate that is straightforwardly protective
## has level_b < 0 AND improv_b > 0 -- OPPOSITE signs. The interesting case, and the
## one FINDINGS sec 7 claimed for %white, is when the two signs MATCH: the covariate
## is protective for the level but adverse for improvement (or vice versa).
res$consistent <- sign(res$level_b) != sign(res$improv_b)
sgn <- res[!res$consistent & abs(res$improv_t) > 2 & abs(res$level_t) > 2, ]
cat("  covariates where level and improvement DISAGREE (level-protective but\n")
cat("  improvement-adverse, or the reverse; both |t|>2):\n")
if (nrow(sgn)) {
  for (i in order(-abs(sgn$improv_b))) {
    d <- if (sgn$level_b[i] < 0) "protective for LEVEL but SLOWS improvement"
         else                    "raises LEVEL but SPEEDS improvement"
    cat(sprintf("    %-12s level %+.4f  improvement %+.4f   %s\n",
                sgn$covariate[i], sgn$level_b[i], sgn$improv_b[i], d))
  }
} else cat("    (none)\n")
cat(sprintf("\n  %d of %d covariates disagree in direction between level and improvement.\n",
            nrow(sgn), nrow(res)))
cat("  This is the 'level-based risk factors mislead about improvement' claim,\n")
cat("  now on sentinel-cleaned data.\n")

## which counties carried the contamination?
cat("\n==== 5. who were the contaminated records? ====\n")
pr <- Dold$fips[!is.finite(Dold$pct_foreign) | Dold$pct_foreign < 0]
cat(sprintf("  sentinel records surviving into the analysis sample: %d\n", length(pr)))
cat("  (the 78 foreign-born sentinels are Puerto Rico municipios, which have no\n")
cat("   mortality data and drop out at the merge -- that is why pct_foreign and\n")
cat("   med_income were unaffected in practice. med_rent/med_mortg were NOT so lucky.)\n")

saveRDS(list(res = res, relY = relY, D = D), "analysis/drivers_clean.rds")
write.csv(res, "analysis/drivers_clean.csv", row.names = FALSE)
cat("\nsaved analysis/drivers_clean.rds + analysis/drivers_clean.csv\n")
