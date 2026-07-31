## 39_deviation_framings.R
## Three ways to frame the target, and they are NOT interchangeable.
##   (1) RAW            impC
##   (2) DEV-NATIONAL   impC - mean(impC)          "does this county differ from the nation?"
##   (3) DEV-OWN        impC - impB                "will this county's own rate change?"
## (3) has never been tested. It is the most actuarially natural framing -- an actuary with an
## assumption based on recent experience wants to know whether to move it -- but it carries a
## severe regression-to-the-mean artefact that must be handled explicitly.

set.seed(20260725); K <- 10
suppressMessages(library(glmnet))
MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist,"pct_farm")
X0 <- readRDS("analysis/credibility_final.rds")$X
D <- merge(X0, MO$C09[,c("fips",covs)], by="fips")
D <- D[complete.cases(D[,c(covs,"impA","impB","impC","seA","seB","seC","expo")]),]
zz <- function(v)(v-mean(v))/sd(v); for(c in covs) D[[c]] <- zz(D[[c]])
D$logE <- zz(log(D$expo)); P <- c(covs,"logE")

cat("=========== THE ARTEFACT, STATED FIRST ===========\n")
cat("Delta = impC - impB contains impB with a NEGATIVE sign, so measurement error in impB\n")
cat("induces mean reversion even if true improvement never changes.\n\n")
vB <- var(D$impB); nB <- mean(D$seB^2); sB <- vB - nB
naive <- (cov(D$impC,D$impB) - vB)/vB
corrd <- (cov(D$impC,D$impB) - sB)/sB
cat(sprintf("  var(impB) = %.2f   of which noise = %.2f (%.0f%%)   signal = %.2f\n", vB, nB, 100*nB/vB, sB))
cat(sprintf("  naive slope of Delta on impB      = %+.3f\n", naive))
cat(sprintf("  noise-corrected slope             = %+.3f\n", corrd))
cat(sprintf("  => %.0f%% of the apparent mean reversion is a measurement artefact\n\n",
            100*(naive-corrd)/abs(naive)))

run <- function(d, tag){
  fo <- sample(rep_len(1:K, nrow(d))); Xm <- as.matrix(d[,P])
  cvr <- function(y){ p <- rep(NA_real_,nrow(d))
    for(k in 1:K){ tr <- fo!=k
      p[!tr] <- predict(cv.glmnet(Xm[tr,], y[tr], alpha=0), Xm[!tr,], s="lambda.min") }
    1 - mean((p-y)^2)/mean(y^2) }
  y1 <- d$impC - mean(d$impC)          # dev-national
  y2 <- (d$impC - d$impB); y2 <- y2 - mean(y2)   # dev-own, centred
  rel1 <- max(0,min(1,1-mean(d$seC^2)/var(d$impC)))
  rel2 <- max(0,min(1,1-mean(d$seC^2+d$seB^2)/var(d$impC-d$impB)))
  cat(sprintf("-- %s (n=%d) --\n", tag, nrow(d)))
  cat(sprintf("   DEV-NATIONAL  reliability %.3f   covariate CV R2 %+.4f  (%.0f%% of ceiling)\n",
              rel1, cvr(y1), 100*cvr(y1)/rel1))
  cat(sprintf("   DEV-OWN       reliability %.3f   covariate CV R2 %+.4f  (%.0f%% of ceiling)\n\n",
              rel2, cvr(y2), 100*cvr(y2)/max(rel2,1e-9)))
}
cat("=========== CAN COVARIATES PREDICT THE CHANGE IN A COUNTY'S OWN RATE? ===========\n")
cat("   (covariates only on the right-hand side, so the artefact does not touch these)\n\n")
run(D, "ALL COUNTIES")
run(D[D$expo>=quantile(D$expo,.75),], "LARGEST 25%")

cat("=========== DOES OWN HISTORY ADD ANYTHING TO THE STRUCTURAL MODEL? ===========\n")
big <- D[D$expo>=quantile(D$expo,.75),]
big$y <- big$impC - mean(big$impC)
f0 <- as.formula(paste("y ~", paste(P, collapse="+")))
f1 <- as.formula(paste("y ~ impB +", paste(P, collapse="+")))
cat(sprintf("   nested F-test for adding own history: p = %.3f\n", anova(lm(f0,big), lm(f1,big))$`Pr(>F)`[2]))
cat(sprintf("   coefficient on own history: %+.4f (t = %.1f)\n",
    summary(lm(f1,big))$coefficients["impB",1], summary(lm(f1,big))$coefficients["impB",3]))
