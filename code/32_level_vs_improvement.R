## 32_level_vs_improvement.R
## Side-by-side, IDENTICAL treatment for both targets. Same predictors (2009 ACS + log
## exposure, strictly pre-period), same 10-fold CV, same within-subset centring, same
## reliability ceiling, same exposure-threshold sweep.
##
##   TARGET 1  LEVEL       = mean log age-standardised mortality rate, 2012-2019
##   TARGET 2  IMPROVEMENT = slope of log ASMR on year, 2012-2019
##
## Purpose is twofold. First, the honest comparison the paper's central claim rests on.
## Second, a VALIDATION: if the level model recovers what the epidemiological literature
## already knows (education, poverty, income dominate), then the method is sound and the
## improvement result cannot be dismissed as a modelling artefact.

suppressMessages({ library(glmnet) })
set.seed(20260725); K <- 10; NB <- 2000

MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist, "pct_farm")
e  <- new.env(); load("spatmort.Rdata", envir = e)

## ---- build BOTH targets on the same 2012-19 window, each with its own SE -------------
mk <- function(df) { d <- aggregate(freq ~ fips+year+bounded_age, df, sum); names(d)[4] <- "deaths"
  p <- aggregate(pop ~ fips+year+bounded_age, df, function(x) x[1])
  merge(d, p, by = c("fips","year","bounded_age")) }
cells <- rbind(mk(get("f_df", envir=e)), mk(get("m_df", envir=e)))
cells <- aggregate(cbind(deaths,pop) ~ fips+year+bounded_age, cells, sum)
cells <- cells[cells$year %in% 2012:2019, ]
std <- tapply(cells$pop, cells$bounded_age, sum); sw <- std/sum(std)
ky  <- with(cells, paste(fips, year))
as1 <- tapply(seq_len(nrow(cells)), ky, function(ix) { s <- cells[ix,]
  sum(sw[as.character(s$bounded_age)] * s$deaths/s$pop) * 1000 })
kk <- do.call(rbind, strsplit(names(as1), " "))
Pn <- data.frame(fips=as.integer(kk[,1]), year=as.integer(kk[,2]), ASMR=as.numeric(as1))
Pn <- Pn[is.finite(Pn$ASMR) & Pn$ASMR > 0, ]; Pn$l <- log(Pn$ASMR)

TG <- do.call(rbind, lapply(split(Pn, Pn$fips), function(s) {
  if (nrow(s) < 6) return(NULL)
  fit <- lm(l ~ I(year - 2015.5), s); co <- summary(fit)$coefficients
  data.frame(fips = s$fips[1],
             level = mean(s$l),  level_se = sd(s$l)/sqrt(nrow(s)),
             improv = -co[2,1]*100, improv_se = co[2,2]*100)
}))
expo <- aggregate(pop ~ fips, aggregate(pop ~ fips+year, unique(
          cells[,c("fips","year","bounded_age","pop")]), sum), mean)
names(expo)[2] <- "expo"
D <- merge(merge(TG, expo, by="fips"), MO$C09[, c("fips", covs)], by="fips")
D <- D[complete.cases(D), ]
zz <- function(v) (v - mean(v))/sd(v)
for (c in covs) D[[c]] <- zz(D[[c]])
D$logE <- zz(log(D$expo))
P <- c(covs, "logE")
cat("counties:", nrow(D), "\n\n")

## ---- identical evaluation machinery for either target --------------------------------
evaluate <- function(d, tgt, setag) {
  y   <- d[[tgt]] - mean(d[[tgt]])
  rel <- max(0, min(1, 1 - mean(d[[setag]]^2)/var(d[[tgt]])))
  fold <- sample(rep_len(1:K, nrow(d))); X <- as.matrix(d[, P])
  p <- rep(NA_real_, nrow(d))
  for (k in 1:K) {
    tr <- fold != k
    cvr <- cv.glmnet(X[tr,], y[tr], alpha = 0)
    p[!tr] <- predict(cvr, X[!tr,], s = "lambda.min")
  }
  c(n = nrow(d), rel = rel, r2 = 1 - mean((p-y)^2)/mean(y^2))
}

cat("=========== A. RELIABILITY OF THE TWO TARGETS (same window, same counties) ===========\n")
for (t in list(c("level","level_se"), c("improv","improv_se"))) {
  r <- max(0, min(1, 1 - mean(D[[t[2]]]^2)/var(D[[t[1]]])))
  cat(sprintf("  %-12s reliability = %.3f   (sd across counties %.3f, mean SE %.3f)\n",
              t[1], r, sd(D[[t[1]]]), mean(D[[t[2]]])))
}
cat("  => the LEVEL is almost perfectly measured; the SLOPE is mostly noise.\n")
cat("     Any comparison that ignores this will mistake noise for 'different drivers'.\n")

cat("\n\n=========== B. PREDICTABILITY vs EXPOSURE THRESHOLD, BOTH TARGETS ===========\n")
cat(sprintf("%10s %7s | %9s %9s %8s | %9s %9s %8s\n", "threshold","n",
            "LVL rel","LVL R2","% ceil","IMP rel","IMP R2","% ceil"))
CURVE <- do.call(rbind, lapply(c(0,.25,.5,.75,.9), function(q) {
  d <- D[D$expo >= quantile(D$expo, q), ]
  a <- evaluate(d, "level","level_se"); b <- evaluate(d, "improv","improv_se")
  cat(sprintf("p%-9.0f %7d | %9.3f %9.3f %7.0f%% | %9.3f %9.3f %7.0f%%\n", 100*q, a["n"],
              a["rel"], a["r2"], 100*a["r2"]/a["rel"], b["rel"], b["r2"], 100*b["r2"]/b["rel"]))
  data.frame(q=q, n=a["n"], lvl_rel=a["rel"], lvl_r2=a["r2"], imp_rel=b["rel"], imp_r2=b["r2"])
}))

cat("\n\n=========== C. SIDE-BY-SIDE DRIVERS (standardised, multivariable) ===========\n")
side <- function(d, tag) {
  fl <- as.formula(paste("level  ~", paste(P, collapse="+")))
  fi <- as.formula(paste("improv ~", paste(P, collapse="+")))
  ml <- lm(fl, d); mi <- lm(fi, d)
  cl <- summary(ml)$coefficients; ci <- summary(mi)$coefficients
  tab <- data.frame(covariate = P,
                    lvl_b = cl[P,1], lvl_t = cl[P,3],
                    imp_b = ci[P,1], imp_t = ci[P,3])
  tab <- tab[order(-abs(tab$lvl_t)), ]
  cat(sprintf("\n-- %s (n=%d).  LEVEL R2 = %.3f   IMPROVEMENT R2 = %.3f --\n",
              tag, nrow(d), summary(ml)$r.squared, summary(mi)$r.squared))
  cat(sprintf("  %-14s %9s %7s | %9s %7s   %s\n","covariate","LEVEL b","t","IMPROV b","t","agree?"))
  for (i in seq_len(nrow(tab))) {
    ag <- if (abs(tab$lvl_t[i]) > 2 & abs(tab$imp_t[i]) > 2) {
            if (sign(tab$lvl_b[i]) != sign(tab$imp_b[i])) "consistent" else "OPPOSES"
          } else if (abs(tab$lvl_t[i]) > 2) "level only"
          else if (abs(tab$imp_t[i]) > 2) "improvement only" else "-"
    cat(sprintf("  %-14s %+9.4f %7.1f | %+9.4f %7.1f   %s\n",
                tab$covariate[i], tab$lvl_b[i], tab$lvl_t[i], tab$imp_b[i], tab$imp_t[i], ag))
  }
  invisible(tab)
}
t_all <- side(D, "ALL COUNTIES")
t_big <- side(D[D$expo >= quantile(D$expo,.75), ], "LARGEST 25% (where improvement is predictable)")

cat("\n\n=========== D. VALIDATION AGAINST WHAT IS KNOWN ABOUT THE LEVEL ===========\n")
cat("  The epidemiological literature is consistent that county mortality LEVEL is driven\n")
cat("  by education, poverty and income. Does our level model recover that ranking?\n\n")
top <- head(t_all[order(-abs(t_all$lvl_t)), ], 6)
for (i in seq_len(nrow(top)))
  cat(sprintf("    %d. %-14s beta %+.4f (t %.1f)\n", i, top$covariate[i], top$lvl_b[i], top$lvl_t[i]))
cat("\n  Improvement's own top drivers, same model, same counties:\n\n")
topi <- head(t_all[order(-abs(t_all$imp_t)), ], 6)
for (i in seq_len(nrow(topi)))
  cat(sprintf("    %d. %-14s beta %+.4f (t %.1f)\n", i, topi$covariate[i], topi$imp_b[i], topi$imp_t[i]))
cat(sprintf("\n  Spearman(|level t|, |improvement t|) across the %d covariates = %+.2f\n",
            nrow(t_all), cor(abs(t_all$lvl_t), abs(t_all$imp_t), method="spearman")))
cat(sprintf("  corr(level, improvement) across counties = %+.3f\n", cor(D$level, D$improv)))

saveRDS(list(curve=CURVE, all=t_all, big=t_big, D=D), "analysis/level_vs_improvement.rds")
write.csv(t_all, "analysis/level_vs_improvement_drivers.csv", row.names = FALSE)
cat("\nsaved analysis/level_vs_improvement.rds + .csv\n")
