## 19_acs_moe.R
## Extract ACS margins of error for the 18 analysis covariates and turn them into
## RELIABILITY RATIOS -- the share of each covariate's cross-county variance that is
## real signal rather than survey sampling noise.
##
## Why this matters: the call explicitly requires ACS sampling variability to be
## addressed. Most analyses say "MOEs exist" and move on. The MOE *is* the sampling
## SD (MOE = 1.645 x SE for a 90% interval), so it can be used quantitatively:
##   - reliability_j = 1 - mean(SE_j^2)/var(X_j observed)
##   - an observed regression slope on X_j is attenuated by roughly that factor
##
## Ratio MOEs follow the Census ACS General Handbook (Appendix: calculating MOEs):
##   sums:        MOE(A+B)  = sqrt(MOE_A^2 + MOE_B^2)
##   proportion:  MOE(X/Y)  = (1/Y) sqrt(MOE_X^2 - p^2 MOE_Y^2)     [X a subset of Y]
##                if the radicand is negative, fall back to the ratio formula:
##                MOE(X/Y)  = (1/Y) sqrt(MOE_X^2 + p^2 MOE_Y^2)

acs <- "socioeconomic-demographic-covariates/acs_counties_2023.csv"
hdr <- strsplit(readLines(acs, n = 1), ",")[[1]]

est_cols <- c("Pop","White_Pop","Black_Pop","Hisp_Pop","FrgnBorn_Pop",
              "Prs_InHH","HH","FamHH","M_HHers_Alone","F_HHers_Alone",
              "Pop_Edu25","M_LessHS","F_LessHS","M_BachOrHigher","F_BachOrHigher",
              "PovLvl_Pop","M_Blw_PovLvl","F_Blw_PovLvl",
              "Med_HHIncome","Gini_Index","Med_Rent","Med_Mortg_HomeCosts",
              "M_Pop_Emp16","F_Pop_Emp16","M_MgmtOcc","F_MgmtOcc",
              "M_ServOcc","F_ServOcc","M_ProdOcc","F_ProdOcc","M_FarmOcc","F_FarmOcc")

## education aggregates carry an adjusted MOE; everything else a plain one
moe_name <- function(v) {
  for (sfx in c("_MOE", "_MOE_ADJ")) if (paste0(v, sfx) %in% hdr) return(paste0(v, sfx))
  NA_character_
}
moe_cols <- vapply(est_cols, moe_name, character(1))
if (any(is.na(moe_cols))) {
  cat("WARNING - no MOE column found for:", paste(est_cols[is.na(moe_cols)], collapse = ", "), "\n")
}

need <- c("Year", "County_FIPS", paste0(est_cols, "_EST"), moe_cols[!is.na(moe_cols)])
cc <- rep("NULL", length(hdr)); cc[match(need, hdr)] <- NA
cat("reading", length(need), "columns from the 378MB ACS file...\n")
A <- read.csv(acs, colClasses = cc)
A$fips <- as.integer(A$County_FIPS)
cat("rows:", nrow(A), " years:", paste(range(A$Year), collapse = "-"), "\n\n")

## ---------------------------------------------------------------------------
## Census sentinel codes (ACS jam values). Two appear in this file:
##   -555555555  estimate is CONTROLLED -> no sampling error -> MOE = 0.
##               Total population is controlled to Census estimates, so Pop_MOE
##               is -555555555 for 3,095 of 3,143 counties. Treating it as a
##               number is what corrupts every population-denominated rate.
##   -888888888  estimate or MOE not available -> genuine NA.
## Document both in the Data Description section.
## ---------------------------------------------------------------------------
SENTINEL <- -222222222                                   # anything below is a jam value
clean_est <- function(x) { x[x <= SENTINEL] <- NA; x }
clean_moe <- function(x) { x[x == -555555555] <- 0; x[x <= SENTINEL] <- NA; x }

n_ctrl <- 0; n_na <- 0
for (v in est_cols) {
  ec <- paste0(v, "_EST");  mc <- moe_cols[[v]]
  if (ec %in% names(A)) { n_na <- n_na + sum(A[[ec]] <= SENTINEL, na.rm = TRUE); A[[ec]] <- clean_est(A[[ec]]) }
  if (!is.na(mc) && mc %in% names(A)) {
    n_ctrl <- n_ctrl + sum(A[[mc]] == -555555555, na.rm = TRUE)
    n_na   <- n_na   + sum(A[[mc]] <= SENTINEL & A[[mc]] != -555555555, na.rm = TRUE)
    A[[mc]] <- clean_moe(A[[mc]])
  }
}
cat(sprintf("sentinels cleaned: %d controlled-estimate MOEs -> 0,  %d unavailable -> NA\n\n",
            n_ctrl, n_na))

E <- function(d, v) d[[paste0(v, "_EST")]]
M <- function(d, v) { cn <- moe_cols[[v]]; if (is.na(cn)) rep(NA_real_, nrow(d)) else d[[cn]] }

moe_sum <- function(...) sqrt(Reduce(`+`, lapply(list(...), function(m) m^2)))

## proportion X/Y with X a subset of Y (Census handbook)
moe_prop <- function(x, mx, y, my) {
  p   <- x / y
  rad <- mx^2 - (p^2) * (my^2)
  neg <- !is.finite(rad) | rad < 0
  rad[neg] <- (mx^2 + (p^2) * (my^2))[neg]          # ratio-formula fallback
  sqrt(rad) / y
}
## general ratio X/Y where X is NOT a subset of Y (used for household size)
moe_ratio <- function(x, mx, y, my) {
  r <- x / y
  sqrt(mx^2 + (r^2) * (my^2)) / y
}

build <- function(d) {
  emp   <- E(d,"M_Pop_Emp16") + E(d,"F_Pop_Emp16")
  m_emp <- moe_sum(M(d,"M_Pop_Emp16"), M(d,"F_Pop_Emp16"))
  occ <- function(a, b) {
    x  <- E(d,a) + E(d,b); mx <- moe_sum(M(d,a), M(d,b))
    list(v = x / emp, m = moe_prop(x, mx, emp, m_emp))
  }
  pair <- function(a, b, den, mden) {
    x  <- E(d,a) + E(d,b); mx <- moe_sum(M(d,a), M(d,b))
    list(v = x / E(d,den), m = moe_prop(x, mx, E(d,den), mden))
  }
  simple <- function(a, den) list(v = E(d,a) / E(d,den),
                                  m = moe_prop(E(d,a), M(d,a), E(d,den), M(d,den)))
  direct <- function(a) list(v = E(d,a), m = M(d,a))

  parts <- list(
    pct_white   = simple("White_Pop","Pop"),
    pct_black   = simple("Black_Pop","Pop"),
    pct_hisp    = simple("Hisp_Pop","Pop"),
    pct_foreign = simple("FrgnBorn_Pop","Pop"),
    hh_size     = list(v = E(d,"Prs_InHH")/E(d,"HH"),
                       m = moe_ratio(E(d,"Prs_InHH"), M(d,"Prs_InHH"), E(d,"HH"), M(d,"HH"))),
    pct_family  = simple("FamHH","HH"),
    pct_alone   = pair("M_HHers_Alone","F_HHers_Alone","HH", M(d,"HH")),
    pct_lessHS  = pair("M_LessHS","F_LessHS","Pop_Edu25", M(d,"Pop_Edu25")),
    pct_bach    = pair("M_BachOrHigher","F_BachOrHigher","Pop_Edu25", M(d,"Pop_Edu25")),
    pct_poverty = pair("M_Blw_PovLvl","F_Blw_PovLvl","PovLvl_Pop", M(d,"PovLvl_Pop")),
    med_income  = direct("Med_HHIncome"),
    gini        = direct("Gini_Index"),
    med_rent    = direct("Med_Rent"),
    med_mortg   = direct("Med_Mortg_HomeCosts"),
    pct_mgmt    = occ("M_MgmtOcc","F_MgmtOcc"),
    pct_service = occ("M_ServOcc","F_ServOcc"),
    pct_prod    = occ("M_ProdOcc","F_ProdOcc"),
    pct_farm    = occ("M_FarmOcc","F_FarmOcc"))

  out <- data.frame(fips = d$fips)
  for (nm in names(parts)) {
    out[[nm]]              <- parts[[nm]]$v
    out[[paste0(nm,"_se")]] <- parts[[nm]]$m / 1.645        # MOE(90%) -> sampling SD
  }
  out
}

covlist <- c("pct_white","pct_black","pct_hisp","pct_foreign","hh_size","pct_family",
             "pct_alone","pct_lessHS","pct_bach","pct_poverty","med_income","gini",
             "med_rent","med_mortg","pct_mgmt","pct_service","pct_prod","pct_farm")

reliability <- function(X, tag) {
  cat("==== RELIABILITY of ACS covariates,", tag, "====\n")
  cat("   reliability = 1 - mean(sampling variance) / observed cross-county variance\n")
  cat("   attenuation: an observed slope is biased toward zero by this factor\n\n")
  cat(sprintf("%-12s %6s %10s %10s %10s %8s\n", "covariate", "n", "sd(obs)", "mean SE", "reliab.", "1/reliab"))
  res <- do.call(rbind, lapply(covlist, function(c) {
    v <- X[[c]]; s <- X[[paste0(c,"_se")]]
    ok <- is.finite(v) & is.finite(s)
    if (sum(ok) < 30) {
      cat(sprintf("%-12s %6d %10s %10s %10s %8s   <- too few usable counties\n",
                  c, sum(ok), "-", "-", "-", "-"))
      return(data.frame(covariate = c, n = sum(ok), sd_obs = NA_real_, mean_se = NA_real_,
                        reliability = NA_real_, inflation = NA_real_, year = tag,
                        stringsAsFactors = FALSE))
    }
    vo <- var(v[ok]); ms <- mean(s[ok]^2)
    rel <- max(0, 1 - ms / vo)
    inf <- if (is.finite(rel) && rel > 0) 1/rel else Inf
    cat(sprintf("%-12s %6d %10.4g %10.4g %10.3f %8.2f\n", c, sum(ok), sqrt(vo), sqrt(ms), rel, inf))
    data.frame(covariate = c, n = sum(ok), sd_obs = sqrt(vo), mean_se = sqrt(ms),
               reliability = rel, inflation = inf, year = tag, stringsAsFactors = FALSE)
  }))
  cat("\n")
  res
}

C09 <- build(A[A$Year == 2009, ])
C19 <- build(A[A$Year == 2019, ])
r09 <- reliability(C09, "2009")
r19 <- reliability(C19, "2019")

## reliability is worst in small counties -- exactly where mortality is also noisiest
cat("==== reliability by county size, 2019 (the compounding problem) ====\n")
C19$popsz <- A$Pop_EST[A$Year == 2019][match(C19$fips, A$fips[A$Year == 2019])]
q <- cut(C19$popsz, quantile(C19$popsz, 0:4/4, na.rm = TRUE), include.lowest = TRUE,
         labels = c("Q1 smallest","Q2","Q3","Q4 largest"))
cat(sprintf("%-12s %12s %10s %10s %10s\n", "covariate", "Q1 smallest", "Q2", "Q3", "Q4 largest"))
for (c in c("pct_bach","pct_poverty","med_income","pct_prod","pct_white")) {
  line <- sapply(levels(q), function(lv) {
    ix <- which(q == lv); v <- C19[[c]][ix]; s <- C19[[paste0(c,"_se")]][ix]
    ok <- is.finite(v) & is.finite(s)
    max(0, 1 - mean(s[ok]^2) / var(v[ok]))
  })
  cat(sprintf("%-12s %12.3f %10.3f %10.3f %10.3f\n", c, line[1], line[2], line[3], line[4]))
}

saveRDS(list(C09 = C09, C19 = C19, rel09 = r09, rel19 = r19, covlist = covlist),
        "analysis/acs_moe.rds")
write.csv(rbind(r09, r19), "analysis/acs_reliability.csv", row.names = FALSE)
cat("\nsaved analysis/acs_moe.rds + analysis/acs_reliability.csv\n")
