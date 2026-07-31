## 22_multivariable_clean.R
## Re-fit script 13's multivariable models on sentinel-cleaned covariates and WITHOUT
## `pct_farm` (which was 100% jam values -- see FINDINGS sec 13). Script 13 reported
## level R2 = 0.62 and improvement R2 = 0.41 with the corrupted variable included.
##
## Also settles two open items from outline v2:
##   - the collinearity caveat (white / manufacturing / poverty are one phenomenon)
##   - the composite "midlife stagnation profile"

set.seed(20260725)

CL  <- readRDS("analysis/drivers_clean.rds")
D   <- CL$D
covs <- CL$res$covariate                       # 17 covariates, pct_farm already dropped
z   <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
for (c in covs) D[[c]] <- z(D[[c]])
D <- D[complete.cases(D[, c(covs, "level", "improv", "se")]), ]
cat("counties:", nrow(D), "  covariates:", length(covs), "\n\n")

f_lvl <- as.formula(paste("level  ~", paste(covs, collapse = "+")))
f_imp <- as.formula(paste("improv ~", paste(covs, collapse = "+")))
m_lvl <- lm(f_lvl, D)
m_imp <- lm(f_imp, D, weights = 1 / D$se^2)

cat("==== 1. MULTIVARIABLE MODELS (clean, no pct_farm) ====\n")
cat(sprintf("  level       R2 = %.3f   (script 13 reported 0.62 WITH the corrupted variable)\n",
            summary(m_lvl)$r.squared))
cat(sprintf("  improvement R2 = %.3f   (script 13 reported 0.41)\n\n",
            summary(m_imp)$r.squared))

tab <- data.frame(covariate = covs,
                  level_b  = coef(m_lvl)[covs],  level_t  = summary(m_lvl)$coefficients[covs, 3],
                  improv_b = coef(m_imp)[covs],  improv_t = summary(m_imp)$coefficients[covs, 3])
tab <- tab[order(-abs(tab$improv_t)), ]
cat(sprintf("%-12s %9s %8s %10s %8s\n", "covariate", "level_b", "t", "improv_b", "t"))
for (i in seq_len(nrow(tab)))
  cat(sprintf("%-12s %9.4f %8.1f %10.4f %8.1f\n",
              tab$covariate[i], tab$level_b[i], tab$level_t[i], tab$improv_b[i], tab$improv_t[i]))

## ---- 2. collinearity: is this one phenomenon or several? -------------------
cat("\n==== 2. COLLINEARITY (the caveat outline v2 flagged) ====\n")
vif <- sapply(covs, function(c) {
  r2 <- summary(lm(as.formula(paste(c, "~", paste(setdiff(covs, c), collapse = "+"))), D))$r.squared
  1 / (1 - r2)
})
for (i in order(-vif)[1:8]) cat(sprintf("  %-12s VIF = %6.1f\n", covs[i], vif[i]))
cat("\n  pairwise correlations among the rural-white-working-class markers:\n")
key <- c("pct_white","pct_prod","pct_poverty","pct_lessHS","pct_bach")
print(round(cor(D[, key]), 2))

## ---- 3. the composite "midlife stagnation profile" -------------------------
## First principal component of the collinear markers, oriented so that HIGH = the
## rural / white / manufacturing / low-education profile.
cat("\n==== 3. COMPOSITE MIDLIFE-STAGNATION PROFILE (PC1 of the collinear markers) ====\n")
## Orient so HIGH = disadvantaged (poverty and low education load positive).
## NOTE: pct_white does NOT belong to this cluster -- see the correlation matrix above,
## corr(pct_white, pct_prod) = 0.04. The FINDINGS sec 8 caveat that white/manufacturing/
## poverty "jointly mark one rural white working-class phenomenon" is NOT supported.
pc <- prcomp(D[, key], scale. = TRUE)
ld <- pc$rotation[, 1]
if (ld["pct_poverty"] < 0) { ld <- -ld; pc$x[, 1] <- -pc$x[, 1] }
cat(sprintf("  PC1 explains %.1f%% of variance in those five markers\n",
            100 * summary(pc)$importance[2, 1]))
cat("  loadings:\n"); for (k in names(ld)) cat(sprintf("    %-12s %+.3f\n", k, ld[k]))
D$profile <- as.numeric(pc$x[, 1])

cat("\n  association of the composite with level and improvement:\n")
cat(sprintf("    level       %+.4f (t = %.1f)\n",
            coef(summary(lm(level ~ profile, D)))[2, 1], coef(summary(lm(level ~ profile, D)))[2, 3]))
mi <- lm(improv ~ profile, D, weights = 1 / D$se^2)
cat(sprintf("    improvement %+.4f (t = %.1f)\n", coef(summary(mi))[2, 1], coef(summary(mi))[2, 3]))

cat("\n  mean improvement by profile tercile:\n")
tc <- cut(D$profile, quantile(D$profile, 0:3/3), include.lowest = TRUE,
          labels = c("low (affluent/educated)", "mid", "HIGH (poor, low-ed, mfg)"))
for (lv in levels(tc)) {
  d <- D[tc == lv, ]
  cat(sprintf("    %-24s improvement %+.3f %%/yr   level %+.3f  (n = %d)\n",
              lv, weighted.mean(d$improv, 1/d$se^2), mean(d$level), nrow(d)))
}

## does the composite beat its parts? (parsimony check)
cat("\n  parsimony: R2 of improvement on...\n")
cat(sprintf("    composite alone      %.3f\n", summary(lm(improv ~ profile, D, weights = 1/D$se^2))$r.squared))
cat(sprintf("    the 5 markers        %.3f\n",
            summary(lm(as.formula(paste("improv ~", paste(key, collapse="+"))), D, weights = 1/D$se^2))$r.squared))
cat(sprintf("    all 17 covariates    %.3f\n", summary(m_imp)$r.squared))

saveRDS(list(tab = tab, vif = vif, pc = pc, D = D), "analysis/multivariable_clean.rds")
write.csv(tab, "analysis/multivariable_clean.csv", row.names = FALSE)
cat("\nsaved analysis/multivariable_clean.rds + .csv\n")
