## 42_decile_appendix.R
## Appendix figure translating the level-versus-improvement result into the
## SOA socioeconomic deciles. Uses only files included in the submission.

set.seed(20260725)

args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
script_dir <- if (length(script_arg)) dirname(normalizePath(script_arg[1])) else getwd()
submission_dir <- normalizePath(file.path(script_dir, ".."))

derived <- read.csv(
  file.path(submission_dir, "data", "REPRODUCIBILITY_county_derived.csv"),
  colClasses = c(fips = "character")
)
operational <- read.csv(
  file.path(submission_dir, "data", "county_MI_assumptions_FINAL.csv"),
  colClasses = c(fips = "character")
)

d <- derived[derived$fips %in% operational$fips & !is.na(derived$Decile), ]
stopifnot(nrow(d) == 3007L, all(sort(unique(d$Decile)) == 1:10))

deciles <- 1:10
summarize_deciles <- function(x) {
  cbind(
    level = sapply(deciles, function(k) {
      exp(mean(x$level_2012_19[x$Decile == k]))
    }),
    improvement = sapply(deciles, function(k) {
      mean(x$improv_2012_19[x$Decile == k])
    })
  )
}

point <- summarize_deciles(d)
counts <- tabulate(d$Decile, nbins = 10)

## Resample states as blocks so the intervals allow counties within a state
## to move together.
states <- unique(d$state_abbr)
B <- 2000L
boot <- array(NA_real_, dim = c(B, length(deciles), 2L))
for (b in seq_len(B)) {
  sampled_states <- sample(states, length(states), replace = TRUE)
  idx <- unlist(
    lapply(sampled_states, function(s) which(d$state_abbr == s)),
    use.names = FALSE
  )
  boot[b, , ] <- summarize_deciles(d[idx, ])
}

lower <- apply(boot, c(2, 3), quantile, probs = 0.025, na.rm = TRUE)
upper <- apply(boot, c(2, 3), quantile, probs = 0.975, na.rm = TRUE)
colnames(lower) <- colnames(point)
colnames(upper) <- colnames(point)

r2_level <- summary(lm(level_2012_19 ~ factor(Decile), data = d))$r.squared
r2_improvement <- summary(lm(improv_2012_19 ~ factor(Decile), data = d))$r.squared

decile_cv_r2 <- function(x) {
  x$target <- x$improv_2012_19 - mean(x$improv_2012_19)
  fold <- sample(rep_len(1:10, nrow(x)))
  prediction <- rep(NA_real_, nrow(x))
  for (k in 1:10) {
    train <- fold != k
    fit <- lm(target ~ factor(Decile), data = x[train, ])
    prediction[!train] <- predict(fit, x[!train, ])
  }
  1 - mean((prediction - x$target)^2) / mean(x$target^2)
}

set.seed(20260725)
cv_r2_all <- decile_cv_r2(d)
large <- d[d$population >= quantile(d$population, 0.75), ]
set.seed(20260725)
cv_r2_large <- decile_cv_r2(large)

SUR <- "#fcfcfb"
INK <- "#0b0b0b"
INK2 <- "#52514e"
GRID <- "#e3e2de"
BLU <- "#2a78d6"
ORG <- "#eb6834"

out <- file.path(submission_dir, "figures", "A2_ses_decile_level_improvement.png")
png(out, width = 1600, height = 820, res = 180, bg = SUR)
par(
  mfrow = c(1, 2),
  mar = c(5.3, 5.2, 4.2, 1.2),
  oma = c(1.5, 0, 4.0, 0),
  bg = SUR,
  family = "sans"
)

draw_panel <- function(y, lo, hi, color, ylim, ylab, heading, r2) {
  plot(
    deciles, y,
    type = "n",
    xlim = c(0.7, 10.3),
    ylim = ylim,
    axes = FALSE,
    xlab = "SOA socioeconomic decile",
    ylab = ylab,
    col.lab = INK2,
    cex.lab = 0.92
  )
  abline(h = pretty(ylim), col = GRID, lty = 3)
  axis(
    1,
    at = deciles,
    labels = deciles,
    col = GRID,
    col.axis = INK2,
    cex.axis = 0.82,
    tcl = -0.25
  )
  axis(
    2,
    las = 1,
    col = GRID,
    col.axis = INK2,
    cex.axis = 0.82,
    tcl = -0.25
  )
  arrows(deciles, lo, deciles, hi, angle = 90, code = 3, length = 0.035,
         col = color, lwd = 1.5)
  lines(deciles, y, col = color, lwd = 3)
  points(deciles, y, pch = 21, bg = SUR, col = color, lwd = 2.2, cex = 1.15)
  title(heading, adj = 0, col.main = INK, cex.main = 1.02, line = 2.0)
  text(
    10.0,
    ylim[2] - 0.06 * diff(ylim),
    sprintf("Categorical decile R² = %.3f", r2),
    adj = c(1, 1),
    col = INK2,
    cex = 0.82
  )
}

level_ylim <- range(lower[, "level"], upper[, "level"])
level_ylim <- level_ylim + c(-0.08, 0.08) * diff(level_ylim)
draw_panel(
  point[, "level"],
  lower[, "level"],
  upper[, "level"],
  BLU,
  level_ylim,
  "2012-2019 mortality rate per 1,000\n(geometric county mean)",
  "Mortality level separates cleanly",
  r2_level
)

improvement_ylim <- range(c(0, lower[, "improvement"], upper[, "improvement"]))
improvement_ylim <- improvement_ylim + c(-0.08, 0.05) * diff(improvement_ylim)
draw_panel(
  point[, "improvement"],
  lower[, "improvement"],
  upper[, "improvement"],
  ORG,
  improvement_ylim,
  "Mortality improvement (% per year)",
  "Short-window improvement does not",
  r2_improvement
)
abline(h = 0, col = INK2, lty = 2, lwd = 1.1)

mtext(
  "1 = most disadvantaged                                      10 = most advantaged",
  side = 1,
  outer = TRUE,
  line = 0.1,
  col = INK2,
  cex = 0.80
)
mtext(
  "The mortality-level gradient does not translate into an eight-year improvement gradient",
  side = 3,
  outer = TRUE,
  adj = 0,
  line = 2.25,
  col = INK,
  cex = 1.16,
  font = 2
)
mtext(
  sprintf(
    "County means by SOA socioeconomic decile | state-resampled 95%% intervals | D1 n = %s, D10 n = %s",
    format(counts[1], big.mark = ","),
    format(counts[10], big.mark = ",")
  ),
  side = 3,
  outer = TRUE,
  adj = 0,
  line = 0.65,
  col = INK2,
  cex = 0.84
)

dev.off()

cat(sprintf("Wrote %s\n", out))
cat(sprintf("Categorical decile R2: level %.4f, improvement %.4f\n",
            r2_level, r2_improvement))
cat(sprintf("Decile-only 10-fold CV R2: all counties %.4f, largest quartile %.4f\n",
            cv_r2_all, cv_r2_large))
