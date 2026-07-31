## 28_mechanism_test.R
## THE MECHANISM TEST. Everything loses to a flat mean when predicting 2012-19, and the
## claimed reason is the post-2012 regime change (a common LEVEL shift that no county-level
## weight can absorb). If that explanation is right, the SAME methods should behave
## differently across a transition WITHOUT such a shift.
##
## So run the identical horse race on A(2000-05) -> B(2006-11) and compare.
set.seed(20260725); NB <- 2000
X <- readRDS("analysis/credibility_final.rds")$X

cat("==== national mean improvement by period (is there a level shift?) ====\n")
for (p in c("A","B","C")) cat(sprintf("  period %s: mean improvement = %+.3f %%/yr\n",
                                      p, mean(X[[paste0("imp",p)]])))
cat(sprintf("\n  A->B shift: %+.3f    B->C shift: %+.3f  <- the regime change\n",
            mean(X$impB)-mean(X$impA), mean(X$impC)-mean(X$impB)))

race <- function(src, tgt, sesrc, label) {
  own <- X[[src]]; y <- X[[tgt]]; se <- X[[sesrc]]
  tau2 <- max(0, var(own) - mean(se^2)); Ze <- tau2/(tau2 + se^2)
  mu <- tapply(own, X$Decile, mean); comp <- mu[as.character(X$Decile)]
  Za <- Ze * X$rho
  P <- list(naive = own, flat = rep(mean(own), length(y)),
            decile = comp, exposure = Ze*own + (1-Ze)*comp,
            adaptive = Za*own + (1-Za)*comp)
  rm2 <- function(p, ix = seq_along(y)) sqrt(mean((p[ix]-y[ix])^2))
  cat(sprintf("\n==== %s ====\n", label))
  for (nm in names(P)) cat(sprintf("  %-12s %.4f\n", nm, rm2(P[[nm]])))
  for (nm in c("adaptive","exposure","naive")) {
    d <- replicate(NB, { ix <- sample(seq_along(y), replace=TRUE); rm2(P[[nm]],ix)-rm2(P$flat,ix) })
    cat(sprintf("  %-12s vs flat: %+.4f [%+.4f,%+.4f]  P(beats flat)=%.3f\n",
                nm, mean(d), quantile(d,.025), quantile(d,.975), mean(d<0)))
  }
  invisible(sapply(P, rm2))
}
race("impA","impB","seA", "A(2000-05) -> B(2006-11)   [no regime change]")
race("impB","impC","seB", "B(2006-11) -> C(2012-19)   [across the 2012 stall]")
