## 34_robustness_battery.R
## Five gaps identified in review, worked one by one.
##   1. Does REGION add anything once county characteristics are conditioned on?
##      (decides whether the regional-persistence thread lives or becomes a footnote)
##   2. Is the large-county signal ONE urban gradient wearing four hats?
##   3. STATE-BLOCK BOOTSTRAP -- every CI so far assumed counties are independent, but
##      the author's own CAR work reports trend spatial correlation near 1. Effective n is
##      far below 3,005 and the published intervals are too narrow.
##   4. Is the RELIABILITY CEILING itself trustworthy? It assumes the OLS slope SE captures
##      all year-to-year volatility. The a = 0.805 exponent hints at extra-Poisson variation.
##   5. MIGRATION -- compositional churn is a candidate EXPLANATION for the improvement
##      noise, not merely a caveat. Population change is the available proxy.

suppressMessages({ library(glmnet) })
set.seed(20260725); K <- 10; NB <- 2000

MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist, "pct_farm")
R  <- readRDS("analysis/credibility_final.rds")$X
e  <- new.env(); load("spatmort.Rdata", envir = e); f <- get("f_df", envir = e)
D  <- merge(R, MO$C09[, c("fips", covs)], by = "fips")
D  <- merge(D, unique(f[, c("fips","state_abbr")]), by = "fips", suffixes = c("", ".y"))
D  <- D[complete.cases(D[, c(covs,"impA","impB","impC","seA","seB","seC","expo","region_name")]), ]
zz <- function(v) (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)
for (c in covs) D[[c]] <- zz(D[[c]])
D$logE <- zz(log(D$expo))
P <- c(covs, "logE")
big <- D[D$expo >= quantile(D$expo, .75), ]
cat("counties:", nrow(D), "  large subset:", nrow(big), "\n")

## ===========================================================================
## 1. DOES REGION SURVIVE CONDITIONING ON COUNTY CHARACTERISTICS?
## ===========================================================================
cat("\n=========== 1. DOES REGION ADD ANYTHING OVER COVARIATES? ===========\n")
pwr <- function(d) { w <- 1/(d$seA^2 + d$seB^2)
  cov.wt(cbind(d$impA-mean(d$impA), d$impB-mean(d$impB)), wt=w, cor=TRUE)$cor[1,2] }

## (a) does the region dummy improve prediction of future improvement, given covariates?
y <- big$impC - mean(big$impC)
fold <- sample(rep_len(1:K, nrow(big)))
cvr2 <- function(fml) {
  p <- rep(NA_real_, nrow(big))
  for (k in 1:K) p[fold==k] <- predict(lm(fml, big[fold!=k, ]), big[fold==k, ])
  1 - mean((p-y)^2)/mean(y^2)
}
big$y <- y
f0 <- as.formula(paste("y ~", paste(P, collapse="+")))
f1 <- as.formula(paste("y ~ region_name +", paste(P, collapse="+")))
cat(sprintf("  CV R2, covariates only          : %.4f\n", cvr2(f0)))
cat(sprintf("  CV R2, covariates + region      : %.4f\n", cvr2(f1)))
cat(sprintf("  nested F-test for region        : p = %.3f\n",
            anova(lm(f0, big), lm(f1, big))$`Pr(>F)`[2]))

## (b) does the PERSISTENCE contrast survive residualising improvement on covariates?
res_on_cov <- function(v, d) residuals(lm(as.formula(paste("v ~", paste(P, collapse="+"))),
                                          data = cbind(d, v = v)))
bigR <- big
bigR$impA <- res_on_cov(big$impA, big); bigR$impB <- res_on_cov(big$impB, big)
cat("\n  persistence rho by region, RAW vs after removing covariate structure:\n")
cat(sprintf("  %-12s %10s %10s\n", "region", "raw", "residualised"))
for (r in sort(unique(big$region_name)))
  cat(sprintf("  %-12s %10.3f %10.3f\n", r,
              pwr(big[big$region_name==r, ]), pwr(bigR[bigR$region_name==r, ])))

## ===========================================================================
## 2. IS THE LARGE-COUNTY SIGNAL ONE FACTOR?
## ===========================================================================
cat("\n\n=========== 2. IS THE LARGE-COUNTY SIGNAL ONE URBAN GRADIENT? ===========\n")
key <- c("pct_black","pct_foreign","pct_service","pct_white")
cat("  correlations among the four carrying covariates (large counties):\n")
print(round(cor(big[, key]), 2))
vif <- sapply(P, function(c) 1/(1 - summary(lm(as.formula(paste(c,"~",
  paste(setdiff(P,c), collapse="+"))), big))$r.squared))
cat("\n  highest VIFs: ", paste(sprintf("%s %.1f", names(sort(-vif))[1:5],
                                        sort(vif, decreasing=TRUE)[1:5]), collapse=" | "), "\n")
pc <- prcomp(big[, key], scale.=TRUE)
cat(sprintf("\n  PC1 of the four explains %.0f%% of their variance\n",
            100*summary(pc)$importance[2,1]))
big$pc1 <- pc$x[,1]
cat(sprintf("  CV R2 using PC1 alone + logE     : %.4f\n", {
  p <- rep(NA_real_, nrow(big))
  for (k in 1:K) p[fold==k] <- predict(lm(y ~ pc1 + logE, big[fold!=k,]), big[fold==k,])
  1 - mean((p-y)^2)/mean(y^2) }))
cat(sprintf("  CV R2 using the four separately  : %.4f\n", {
  p <- rep(NA_real_, nrow(big))
  fk <- as.formula(paste("y ~ logE +", paste(key, collapse="+")))
  for (k in 1:K) p[fold==k] <- predict(lm(fk, big[fold!=k,]), big[fold==k,])
  1 - mean((p-y)^2)/mean(y^2) }))
cat(sprintf("  CV R2 all %d predictors           : %.4f\n", length(P), cvr2(f0)))

## ===========================================================================
## 3. STATE-BLOCK BOOTSTRAP
## ===========================================================================
cat("\n\n=========== 3. STATE-BLOCK BOOTSTRAP (spatial dependence) ===========\n")
cat("   resample STATES with replacement, keep all their counties.\n")
cat("   widens every interval to reflect that counties are not independent.\n\n")
states <- unique(D$state_abbr)
blockboot <- function(fun, dat, R = 1000) {
  out <- replicate(R, {
    st <- sample(states, length(states), replace = TRUE)
    d  <- do.call(rbind, lapply(st, function(s) dat[dat$state_abbr == s, ]))
    tryCatch(fun(d), error = function(e) NA_real_)
  })
  out[is.finite(out)]
}
cat(sprintf("%-14s %9s %24s %24s\n", "region", "rho", "county bootstrap 95%", "STATE-BLOCK 95%"))
for (r in sort(unique(D$region_name))) {
  dr <- D[D$region_name == r, ]
  cb <- replicate(NB, pwr(dr[sample.int(nrow(dr), replace=TRUE), ]))
  sb <- blockboot(pwr, dr)
  cat(sprintf("%-14s %9.3f    [%6.3f, %6.3f]      [%6.3f, %6.3f]\n", r, pwr(dr),
              quantile(cb,.025,na.rm=TRUE), quantile(cb,.975,na.rm=TRUE),
              quantile(sb,.025), quantile(sb,.975)))
}
cat("\n  same treatment for the headline predictability number (large counties):\n")
r2fun <- function(d) {
  if (nrow(d) < 200) return(NA_real_)
  yy <- d$impC - mean(d$impC); X <- as.matrix(d[, P])
  fo <- sample(rep_len(1:5, nrow(d))); p <- rep(NA_real_, nrow(d))
  for (k in 1:5) { tr <- fo!=k
    p[!tr] <- predict(cv.glmnet(X[tr,], yy[tr], alpha=0), X[!tr,], s="lambda.min") }
  1 - mean((p-yy)^2)/mean(yy^2)
}
sb <- blockboot(r2fun, big, R = 300)
cat(sprintf("  large-county ridge CV R2 = %.3f   STATE-BLOCK 95%% [%.3f, %.3f]\n",
            r2fun(big), quantile(sb,.025), quantile(sb,.975)))

## ===========================================================================
## 4. IS THE RELIABILITY CEILING TRUSTWORTHY?
## ===========================================================================
cat("\n\n=========== 4. ARE THE OLS SLOPE SEs UNDERSTATING VOLATILITY? ===========\n")
cat("   Split 2012-19 into two halves, fit a slope in each. If the OLS SE captures all\n")
cat("   volatility, var(half1 - half2) should equal the sum of their squared SEs.\n\n")
mk <- function(df){ d<-aggregate(freq~fips+year+bounded_age,df,sum);names(d)[4]<-"deaths"
  p<-aggregate(pop~fips+year+bounded_age,df,function(x)x[1]); merge(d,p,by=c("fips","year","bounded_age")) }
cells <- rbind(mk(get("f_df",envir=e)), mk(get("m_df",envir=e)))
cells <- aggregate(cbind(deaths,pop)~fips+year+bounded_age, cells, sum)
std <- tapply(cells$pop, cells$bounded_age, sum); sw <- std/sum(std)
asmr_slope <- function(yrs) {
  s <- cells[cells$year %in% yrs, ]
  ky <- with(s, paste(fips, year))
  a <- tapply(seq_len(nrow(s)), ky, function(ix){ q<-s[ix,]
        sum(sw[as.character(q$bounded_age)]*q$deaths/q$pop)*1000 })
  kk <- do.call(rbind, strsplit(names(a)," "))
  Q <- data.frame(fips=as.integer(kk[,1]), year=as.integer(kk[,2]), l=log(as.numeric(a)))
  Q <- Q[is.finite(Q$l), ]
  do.call(rbind, lapply(split(Q, Q$fips), function(z){
    if (nrow(z) < 4) return(NULL)
    co <- summary(lm(l ~ year, z))$coefficients
    data.frame(fips=z$fips[1], b=-co[2,1]*100, se=co[2,2]*100) }))
}
h1 <- asmr_slope(2012:2015); h2 <- asmr_slope(2016:2019)
names(h1)[2:3] <- c("b1","se1"); names(h2)[2:3] <- c("b2","se2")
H <- merge(h1, h2, by="fips"); H <- H[complete.cases(H), ]
emp <- var(H$b1 - H$b2); thy <- mean(H$se1^2 + H$se2^2)
cat(sprintf("  empirical var(half1 - half2) = %.2f\n", emp))
cat(sprintf("  predicted by the OLS SEs     = %.2f\n", thy))
cat(sprintf("  ratio = %.2f  =>  SEs are %s\n", emp/thy,
    ifelse(emp/thy > 1.15, "UNDERSTATED; reliability ceilings are OPTIMISTIC",
    ifelse(emp/thy < .85, "overstated", "about right"))))

## ===========================================================================
## 5. MIGRATION / COMPOSITIONAL CHURN
## ===========================================================================
cat("\n\n=========== 5. DOES POPULATION CHURN EXPLAIN THE IMPROVEMENT NOISE? ===========\n")
pp <- aggregate(pop ~ fips + year, unique(f[, c("fips","year","bounded_age","pop")]), sum)
g <- merge(pp[pp$year==2012, c("fips","pop")], pp[pp$year==2019, c("fips","pop")],
           by="fips", suffixes=c("_12","_19"))
g$growth <- 100*(g$pop_19/g$pop_12 - 1)
M <- merge(D, g[, c("fips","growth")], by="fips")
M$growth_z <- zz(M$growth)
cat(sprintf("  county population change 2012-19: median %+.1f%%, IQR [%+.1f, %+.1f]\n",
            median(M$growth), quantile(M$growth,.25), quantile(M$growth,.75)))
cat(sprintf("  corr(growth, 2012-19 improvement) = %+.3f\n", cor(M$growth, M$impC)))
Mb <- M[M$expo >= quantile(M$expo,.75), ]
cat(sprintf("  corr among LARGE counties          = %+.3f\n", cor(Mb$growth, Mb$impC)))
yb <- Mb$impC - mean(Mb$impC); fo <- sample(rep_len(1:K, nrow(Mb)))
cvb <- function(fml){ p<-rep(NA_real_,nrow(Mb))
  for(k in 1:K) p[fo==k] <- predict(lm(fml, Mb[fo!=k,]), Mb[fo==k,]); 1-mean((p-yb)^2)/mean(yb^2) }
Mb$y <- yb
cat(sprintf("\n  CV R2 without growth : %.4f\n", cvb(as.formula(paste("y ~", paste(P, collapse="+"))))))
cat(sprintf("  CV R2 with growth    : %.4f\n", cvb(as.formula(paste("y ~ growth_z +", paste(P, collapse="+"))))))
cat(sprintf("  growth coefficient   : %+.4f (t = %.1f)\n",
            summary(lm(as.formula(paste("y ~ growth_z +", paste(P, collapse="+"))), Mb))$coefficients["growth_z",1],
            summary(lm(as.formula(paste("y ~ growth_z +", paste(P, collapse="+"))), Mb))$coefficients["growth_z",3]))

saveRDS(list(H=H, emp=emp, thy=thy), "analysis/robustness_battery.rds")
cat("\nsaved analysis/robustness_battery.rds\n")
