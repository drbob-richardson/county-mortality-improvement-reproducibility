## 41_operational_restricted.R
## Builds the practitioner-facing county adjustment file without racial composition,
## Hispanic share, or foreign-born share. The full model remains a research diagnostic;
## this restricted specification is the operational deliverable described in the paper.

suppressMessages({
  library(glmnet)
  library(maps)
})
set.seed(20260725)

K <- 10
PROTECTED <- c("pct_white", "pct_black", "pct_hisp", "pct_foreign")

MO <- readRDS("analysis/acs_moe.rds")
all_covs <- setdiff(MO$covlist, "pct_farm")
operational_covs <- setdiff(all_covs, PROTECTED)
L <- readRDS("analysis/level_vs_improvement.rds")$D

e <- new.env()
load("spatmort.Rdata", envir = e)
nm <- unique(get("f_df", envir = e)[,
  c("fips", "county_name", "state_abbr", "region_name")
])
dec <- readRDS("analysis/dec_map.rds")

D <- merge(merge(L, nm, by = "fips"), dec, by = "fips", all.x = TRUE)
## Retain the same 3,007-county complete-case sample used by the research model.
D <- D[complete.cases(D[, c(all_covs, "improv", "improv_se", "expo")]), ]
D$logE_raw <- log(D$expo)
D$logEc <- D$logE_raw - mean(D$logE_raw)
D$dev <- D$improv - mean(D$improv)

P <- c(operational_covs, "logE")
X <- as.matrix(D[, P])
wts <- 1 / D$improv_se^2

## Out-of-fold structural deviations for the published county file.
fold <- sample(rep_len(1:K, nrow(D)))
D$restricted_deviation <- NA_real_
for (k in 1:K) {
  tr <- fold != k
  fit <- cv.glmnet(X[tr, ], D$dev[tr], alpha = 0, weights = wts[tr])
  D$restricted_deviation[!tr] <- as.numeric(
    predict(fit, X[!tr, ], s = "lambda.min")
  )
}

cal <- lm(dev ~ 0 + restricted_deviation +
            restricted_deviation:logEc, data = D)
cc <- coef(cal)
D$credibility_lambda <- pmax(
  0,
  pmin(1, cc[1] + cc[2] * D$logEc)
)

baseline <- mean(D$improv)
D$illustrative_mi <- baseline +
  D$credibility_lambda * D$restricted_deviation

## Fully nested evaluation: the ridge model, calibration, and central baseline are
## estimated inside each outer training set.
outer <- sample(rep_len(1:K, nrow(D)))
D$nested_prediction <- NA_real_
D$nested_flat <- NA_real_
for (o in 1:K) {
  tr <- outer != o
  te <- !tr
  train_index <- which(tr)
  train_baseline <- mean(D$improv[tr])
  train_dev <- D$improv[tr] - train_baseline
  train_log_center <- mean(D$logE_raw[tr])

  inner <- sample(rep_len(1:5, sum(tr)))
  inner_prediction <- rep(NA_real_, sum(tr))
  for (j in 1:5) {
    inner_train <- inner != j
    fit <- cv.glmnet(
      X[train_index[inner_train], , drop = FALSE],
      train_dev[inner_train],
      alpha = 0,
      weights = wts[train_index[inner_train]]
    )
    inner_prediction[!inner_train] <- as.numeric(predict(
      fit,
      X[train_index[!inner_train], , drop = FALSE],
      s = "lambda.min"
    ))
  }

  calibration_data <- data.frame(
    dev = train_dev,
    pred = inner_prediction,
    logEc = D$logE_raw[tr] - train_log_center
  )
  nested_cal <- lm(dev ~ 0 + pred + pred:logEc, data = calibration_data)
  nested_cc <- coef(nested_cal)

  final_fit <- cv.glmnet(
    X[tr, , drop = FALSE],
    train_dev,
    alpha = 0,
    weights = wts[tr]
  )
  test_deviation <- as.numeric(predict(
    final_fit,
    X[te, , drop = FALSE],
    s = "lambda.min"
  ))
  test_lambda <- pmax(
    0,
    pmin(1, nested_cc[1] +
      nested_cc[2] * (D$logE_raw[te] - train_log_center))
  )
  D$nested_prediction[te] <- train_baseline + test_lambda * test_deviation
  D$nested_flat[te] <- train_baseline
}

rmse <- function(actual, predicted) sqrt(mean((actual - predicted)^2))
D$population_quartile <- cut(
  D$expo,
  quantile(D$expo, 0:4 / 4),
  include.lowest = TRUE,
  labels = c("Q1 small", "Q2", "Q3", "Q4 large")
)

cat("=========== RESTRICTED OPERATIONAL MODEL ===========\n")
cat("counties:", nrow(D), "\n")
cat("excluded:", paste(PROTECTED, collapse = ", "), "\n")
cat(sprintf("equal-county baseline: %+.3f %%/yr\n", baseline))
cat(sprintf(
  "lambda(E) = %.3f + %.3f x [log(E) - mean log(E)]\n",
  cc[1], cc[2]
))
cat(sprintf(
  "lambda reaches 0.5 near %.0f residents\n",
  exp((0.5 - cc[1]) / cc[2] + mean(D$logE_raw))
))
cat(sprintf(
  "counties with lambda below 0.10: %d (%.1f%%)\n\n",
  sum(D$credibility_lambda < .10),
  100 * mean(D$credibility_lambda < .10)
))
cat(sprintf(
  "%-12s %8s %12s %12s %10s\n",
  "quartile", "n", "flat RMSE", "model RMSE", "gain"
))
quartile_metrics <- matrix(
  NA_real_,
  nrow = 3,
  ncol = length(levels(D$population_quartile)),
  dimnames = list(
    c("flat", "model", "gain"),
    levels(D$population_quartile)
  )
)
for (q in levels(D$population_quartile)) {
  ix <- which(D$population_quartile == q)
  flat <- rmse(D$improv[ix], D$nested_flat[ix])
  model <- rmse(D$improv[ix], D$nested_prediction[ix])
  gain <- 100 * (flat - model) / flat
  quartile_metrics[, q] <- c(flat, model, gain)
  cat(sprintf(
    "%-12s %8d %12.4f %12.4f %9.1f%%\n",
    q, length(ix), flat, model, gain
  ))
}

out <- data.frame(
  fips = sprintf("%05d", as.integer(D$fips)),
  county = D$county_name,
  state = D$state_abbr,
  region = D$region_name,
  ses_decile = D$Decile,
  exposure = round(D$expo),
  observed_improvement_2012_19 = round(D$improv, 3),
  observed_se = round(D$improv_se, 3),
  all_county_baseline_2012_19 = round(baseline, 3),
  restricted_structural_deviation = round(D$restricted_deviation, 3),
  credibility_lambda = round(D$credibility_lambda, 3),
  illustrative_mi_equal_county_baseline = round(D$illustrative_mi, 3),
  model_specification = "restricted_operational"
)
out <- out[order(-out$exposure), ]
write.csv(
  out,
  "data/county_MI_assumptions_FINAL.csv",
  row.names = FALSE,
  quote = TRUE
)

## Practitioner-facing figures use the same restricted operational model as the CSV.
SUR <- "#fcfcfb"
INK <- "#0b0b0b"
INK2 <- "#52514e"
GRID <- "#e3e2de"
BLU <- "#2a78d6"
YEL <- "#eda100"
SEQ <- c(
  "#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec",
  "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab",
  "#184f95", "#104281", "#0d366b"
)
open_png <- function(file, width, height) {
  png(file, width = width, height = height, res = 150, bg = SUR)
}
draw_axis <- function(...) {
  axis(..., col = GRID, col.axis = INK2, cex.axis = .85, tcl = -.25)
}

open_png("figures/F4_deliverable_value.png", 1250, 820)
par(mar = c(5, 5.5, 5, 2), bg = SUR)
bars <- barplot(
  quartile_metrics[c("flat", "model"), ],
  beside = TRUE,
  col = c(YEL, BLU),
  border = SUR,
  space = c(0, .9),
  ylim = c(0, max(quartile_metrics[c("flat", "model"), ]) * 1.2),
  axes = FALSE,
  names.arg = rep("", 4),
  ylab = "RMSE vs realised 2012-2019 improvement",
  col.lab = INK2,
  cex.lab = .95
)
draw_axis(2)
axis(
  1,
  at = colMeans(bars),
  labels = c("smallest 25%", "2nd quartile", "3rd quartile", "largest 25%"),
  col = GRID,
  col.axis = INK,
  cex.axis = .9,
  tcl = 0
)
for (j in 1:4) {
  for (i in 1:2) {
    value <- quartile_metrics[c("flat", "model")[i], j]
    text(
      bars[i, j],
      value,
      sprintf("%.2f", value),
      pos = 3,
      cex = .78,
      col = INK,
      xpd = NA
    )
  }
}
legend(
  "topright",
  legend = c("all-county baseline", "restricted structural adjustment"),
  fill = c(YEL, BLU),
  border = SUR,
  bty = "n",
  cex = .9,
  text.col = INK
)
title(
  "The restricted adjustment improves prediction in the largest quartile",
  adj = 0,
  col.main = INK,
  cex.main = 1.1,
  line = 2.2
)
mtext(
  "fully nested cross-validation; protected-characteristic predictors excluded",
  side = 3,
  adj = 0,
  line = .8,
  col = INK2,
  cex = .85
)
dev.off()

data(county.fips)
poly <- map("county", plot = FALSE, fill = TRUE)
polygon_fips <- county.fips$fips[match(poly$names, county.fips$polyname)]
mapped_lambda <- D$credibility_lambda[match(polygon_fips, D$fips)]
breaks <- c(-Inf, .001, .05, .15, .30, .50, .70, .90, Inf)
color_index <- cut(mapped_lambda, breaks, labels = FALSE)
ramp <- SEQ[round(seq(1, length(SEQ), length.out = length(breaks) - 1))]

open_png("figures/F3_map_credibility.png", 1500, 950)
par(mar = c(1, 1, 4.5, 1), bg = SUR)
map(
  "county",
  fill = TRUE,
  col = ifelse(is.na(color_index), "#efeeea", ramp[color_index]),
  border = NA,
  resolution = 0,
  lty = 1,
  projection = "albers",
  par = c(29.5, 45.5)
)
map(
  "state",
  add = TRUE,
  col = SUR,
  lwd = .8,
  projection = "albers",
  par = c(29.5, 45.5)
)
title(
  "Operational weight placed on the restricted structural adjustment",
  adj = 0,
  col.main = INK,
  cex.main = 1.12
)
mtext(
  "darker counties receive more weight; pale counties remain near the selected baseline",
  side = 3,
  adj = 0,
  line = .4,
  col = INK2,
  cex = .85
)
legend(
  "bottomright",
  legend = c(
    "0 (selected baseline)", "0.001-0.05", "0.05-0.15", "0.15-0.30",
    "0.30-0.50", "0.50-0.70", "0.70-0.90", "> 0.90"
  ),
  fill = ramp,
  border = SUR,
  bty = "n",
  cex = .8,
  text.col = INK,
  title = expression(lambda)
)
dev.off()

saveRDS(
  list(
    D = D,
    calibration = cal,
    baseline = baseline,
    operational_covariates = operational_covs,
    excluded_covariates = PROTECTED
  ),
  "analysis/operational_restricted.rds"
)
writeLines(
  capture.output(sessionInfo()),
  "code/sessionInfo.txt"
)
cat("\nwrote data/county_MI_assumptions_FINAL.csv\n")
cat("wrote code/sessionInfo.txt\n")
