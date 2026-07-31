## 35_sex_and_covid.R
## Two sensitivities a reviewer will certainly ask for.
##   SEX   -- everything so far pools both sexes. Actuaries price by sex and the gradients
##            differ (sec 1-2). Does the headline hold separately?
##   COVID -- the analysis stops at 2019. The essay publishes in autumn 2026 to an audience
##            that thinks about little else. What happens if 2020-21 are included?
##
## Headline being tested: 2009 ACS covariates predict 2012-19 improvement in large counties
## (ridge CV R2 ~ 0.19 at p75), and not at all across all counties.

suppressMessages({ library(glmnet) })
set.seed(20260725); K <- 10

MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist, "pct_farm")
e  <- new.env(); load("spatmort.Rdata", envir = e)

mkc <- function(df) { d <- aggregate(freq ~ fips+year+bounded_age, df, sum); names(d)[4] <- "deaths"
  p <- aggregate(pop ~ fips+year+bounded_age, df, function(x) x[1])
  merge(d, p, by = c("fips","year","bounded_age")) }
CF <- mkc(get("f_df", envir=e)); CM <- mkc(get("m_df", envir=e))
CB <- aggregate(cbind(deaths,pop) ~ fips+year+bounded_age, rbind(CF,CM), sum)

## improvement + level over an arbitrary window, for a given cell set
build <- function(cells, yrs) {
  s <- cells[cells$year %in% yrs, ]
  std <- tapply(s$pop, s$bounded_age, sum); sw <- std/sum(std)
  ky <- with(s, paste(fips, year))
  a  <- tapply(seq_len(nrow(s)), ky, function(ix) { q <- s[ix,]
        sum(sw[as.character(q$bounded_age)] * q$deaths/q$pop) * 1000 })
  kk <- do.call(rbind, strsplit(names(a), " "))
  Q  <- data.frame(fips=as.integer(kk[,1]), year=as.integer(kk[,2]), l=log(as.numeric(a)))
  Q  <- Q[is.finite(Q$l), ]
  ex <- aggregate(pop ~ fips, aggregate(pop ~ fips+year,
         unique(s[,c("fips","year","bounded_age","pop")]), sum), mean)
  names(ex)[2] <- "expo"
  out <- do.call(rbind, lapply(split(Q, Q$fips), function(z) {
    if (nrow(z) < max(4, length(yrs)-2)) return(NULL)
    co <- summary(lm(l ~ I(year-mean(yrs)), z))$coefficients
    data.frame(fips=z$fips[1], imp=-co[2,1]*100, se=co[2,2]*100) }))
  merge(out, ex, by="fips")
}

zz <- function(v) (v-mean(v,na.rm=TRUE))/sd(v,na.rm=TRUE)
test <- function(cells, yrs, label) {
  T <- build(cells, yrs)
  D <- merge(T, MO$C09[, c("fips", covs)], by="fips"); D <- D[complete.cases(D), ]
  for (c in covs) D[[c]] <- zz(D[[c]])
  D$logE <- zz(log(D$expo)); P <- c(covs,"logE")
  row <- function(d, tag) {
    y <- d$imp - mean(d$imp); X <- as.matrix(d[,P])
    rel <- max(0, min(1, 1 - mean(d$se^2)/var(d$imp)))
    fo <- sample(rep_len(1:K, nrow(d))); p <- rep(NA_real_, nrow(d))
    for (k in 1:K) { tr <- fo!=k
      p[!tr] <- predict(cv.glmnet(X[tr,], y[tr], alpha=0), X[!tr,], s="lambda.min") }
    r2 <- 1 - mean((p-y)^2)/mean(y^2)
    cat(sprintf("   %-16s n=%4d  mean imp %+6.2f%%/yr  reliab %.3f  ridge CV R2 %+.4f\n",
                tag, nrow(d), mean(d$imp), rel, r2))
    r2
  }
  cat(sprintf("\n-- %s --\n", label))
  a <- row(D, "all counties")
  b <- row(D[D$expo >= quantile(D$expo,.75), ], "largest 25%")
  c(all=a, big=b)
}

cat("=========== SEX SENSITIVITY (target window 2012-2019) ===========\n")
S <- rbind(both = test(CB, 2012:2019, "BOTH SEXES (as published)"),
           female = test(CF, 2012:2019, "FEMALE only"),
           male   = test(CM, 2012:2019, "MALE only"))

cat("\n\n=========== COVID SENSITIVITY (both sexes) ===========\n")
C <- rbind(`2012-2019` = test(CB, 2012:2019, "2012-2019  pre-COVID (as published)"),
           `2012-2021` = test(CB, 2012:2021, "2012-2021  INCLUDING COVID"),
           `2014-2021` = test(CB, 2014:2021, "2014-2021  COVID-weighted window"))

cat("\n\n=========== SUMMARY ===========\n")
cat("ridge CV R2, largest 25% of counties:\n")
cat(sprintf("  both sexes  %.4f | female %.4f | male %.4f\n", S["both","big"], S["female","big"], S["male","big"]))
cat(sprintf("  pre-COVID   %.4f | incl 2020-21 %.4f | 2014-21 %.4f\n",
            C["2012-2019","big"], C["2012-2021","big"], C["2014-2021","big"]))
cat("\nridge CV R2, ALL counties (should stay near zero throughout):\n")
cat(sprintf("  both %.4f | female %.4f | male %.4f | inclCOVID %.4f\n",
            S["both","all"], S["female","all"], S["male","all"], C["2012-2021","all"]))
saveRDS(list(sex=S, covid=C), "analysis/sex_covid_sensitivity.rds")
cat("\nsaved analysis/sex_covid_sensitivity.rds\n")
