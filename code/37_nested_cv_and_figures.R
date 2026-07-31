## 37_nested_cv_and_figures.R
## (a) NESTED CV on lambda. In script 36 the ridge predictions were out-of-fold but lambda
##     itself was fitted on all 3,007 counties using those predictions, so the reported 7.5%
##     large-county gain is mildly optimistic. Here the whole pipeline -- ridge AND lambda --
##     is fitted inside an outer fold and evaluated on data it has never seen.
## (b) The figure set, rebuilt around what survived. Retires fig9/fig11/fig13, which were
##     built on the regional weight that script 34 retired.

suppressMessages({ library(glmnet); library(maps) })
set.seed(20260725)

SUR<-"#fcfcfb"; INK<-"#0b0b0b"; INK2<-"#52514e"; GRID<-"#e3e2de"
BLU<-"#2a78d6"; ORG<-"#eb6834"; AQA<-"#1baf7a"; YEL<-"#eda100"
SEQ <- c("#cde2fb","#b7d3f6","#9ec5f4","#86b6ef","#6da7ec","#5598e7","#3987e5",
         "#2a78d6","#256abf","#1c5cab","#184f95","#104281","#0d366b")
op <- function(f,w,h) png(f, width=w, height=h, res=150, bg=SUR)
ax <- function(...) axis(..., col=GRID, col.axis=INK2, cex.axis=.85, tcl=-.25)

FD <- readRDS("analysis/deliverable_final.rds"); D <- FD$D; natmean <- FD$natmean
MO <- readRDS("analysis/acs_moe.rds"); covs <- setdiff(MO$covlist,"pct_farm")
P  <- c(covs,"logE")
X  <- as.matrix(D[,P]); wts <- 1/D$improv_se^2

## ===========================================================================
## (a) NESTED CV
## ===========================================================================
cat("=========== NESTED CV: is the 7.5% large-county gain real? ===========\n")
KO <- 10
outer <- sample(rep_len(1:KO, nrow(D)))
D$MI_nested <- NA_real_
for (o in 1:KO) {
  tr <- outer != o
  ## inner: out-of-fold ridge predictions WITHIN the training set only
  inner <- sample(rep_len(1:5, sum(tr)))
  itr <- which(tr)
  pin <- rep(NA_real_, length(itr))
  for (j in 1:5) {
    a <- itr[inner != j]; b <- itr[inner == j]
    cv <- cv.glmnet(X[a,], D$dev[a], alpha=0, weights=wts[a])
    pin[inner == j] <- predict(cv, X[b,], s="lambda.min")
  }
  ## calibrate lambda on the training set only
  dtr <- data.frame(dev = D$dev[itr], pred = pin,
                    logEc = D$logEc[itr])
  cal <- lm(dev ~ 0 + pred + pred:logEc, dtr); cc <- coef(cal)
  ## fit ridge on the full training set, apply to held-out fold
  cvf <- cv.glmnet(X[tr,], D$dev[tr], alpha=0, weights=wts[tr])
  pte <- as.numeric(predict(cvf, X[!tr,], s="lambda.min"))
  lte <- pmax(0, pmin(1, cc[1] + cc[2]*D$logEc[!tr]))
  D$MI_nested[!tr] <- natmean + lte * pte
}
rm2 <- function(p, ix) sqrt(mean((p[ix]-D$improv[ix])^2))
D$eq <- cut(D$expo, quantile(D$expo,0:4/4), include.lowest=TRUE,
            labels=c("Q1 small","Q2","Q3","Q4 large"))
cat(sprintf("%-12s %8s %11s %13s %13s\n","stratum","n","flat","script 36","NESTED"))
GAIN <- c()
for (q in levels(D$eq)) {
  ix <- which(D$eq==q)
  a <- rm2(rep(natmean,nrow(D)),ix); b <- rm2(D$MI,ix); c3 <- rm2(D$MI_nested,ix)
  GAIN[q] <- 100*(a-c3)/a
  cat(sprintf("%-12s %8d %11.4f %13.4f %13.4f  (%+.1f%%)\n", q, length(ix), a, b, c3, GAIN[q]))
}
ixq <- which(D$eq=="Q4 large")
bd <- replicate(2000, { s <- sample(ixq, replace=TRUE)
  rm2(D$MI_nested,s) - rm2(rep(natmean,nrow(D)),s) })
cat(sprintf("\n  Q4 nested vs flat: %+.4f [%+.4f,%+.4f]  P(beats) = %.3f\n",
            mean(bd), quantile(bd,.025), quantile(bd,.975), mean(bd<0)))

## ===========================================================================
## (b) FIG 15 -- THE CENTRAL EXHIBIT: predictability vs county size
## ===========================================================================
cat("\n=========== building fig15: the threshold curve ===========\n")
qs <- c(0,.25,.4,.5,.6,.7,.75,.8,.85,.9,.95)
CV <- do.call(rbind, lapply(qs, function(q) {
  d <- D[D$expo >= quantile(D$expo,q), ]
  if (nrow(d) < 150) return(NULL)
  y <- d$improv - mean(d$improv); Xs <- as.matrix(d[,P])
  rel <- max(0, min(1, 1 - mean(d$improv_se^2)/var(d$improv)))
  fo <- sample(rep_len(1:10, nrow(d))); p <- rep(NA_real_, nrow(d))
  for (k in 1:10) { tr <- fo!=k
    p[!tr] <- predict(cv.glmnet(Xs[tr,], y[tr], alpha=0), Xs[!tr,], s="lambda.min") }
  data.frame(q=q, n=nrow(d), medpop=median(d$expo), rel=rel,
             r2=1-mean((p-y)^2)/mean(y^2))
}))
CV$pc <- 100*CV$r2/CV$rel
print(CV, row.names=FALSE)

op("analysis/fig15_threshold_curve.png", 1300, 850)
par(mar=c(5,5,5,5.5), bg=SUR)
plot(CV$medpop, CV$r2, type="n", log="x", ylim=c(0,.72), axes=FALSE,
     xlab="county size  (median population of counties at or above the threshold, log scale)",
     ylab="out-of-sample R²  (ridge, 10-fold CV)", col.lab=INK2, cex.lab=.95)
for (h in seq(0,.5,.1)) abline(h=h, col=GRID, lty=3)
lines(CV$medpop, CV$rel, col=INK2, lwd=2, lty=2)
lines(CV$medpop, CV$r2, col=BLU, lwd=4)
points(CV$medpop, CV$r2, pch=19, col=BLU, cex=1.5)
points(CV$medpop, CV$r2, pch=21, col=SUR, cex=1.5, lwd=2)
ax(1, at=c(2e4,5e4,1e5,2e5,5e5), labels=c("20k","50k","100k","200k","500k"))
ax(2, at=seq(0,.7,.1))
text(CV$medpop[1], CV$r2[1]+.035, sprintf("all counties\nR² = %.3f", CV$r2[1]),
     adj=c(0,0), col=INK, cex=.82)
text(tail(CV$medpop,1), tail(CV$r2,1)-.02, sprintf("largest 5%%\nR² = %.2f  ", tail(CV$r2,1)),
     adj=c(1,1), col=INK, cex=.82, font=2)
text(CV$medpop[3], .49, "ceiling = estimated share of\nthe target that is signal",
     adj=c(0,.5), col=INK2, cex=.8)
title("Mortality improvement becomes predictable only in large counties",
      adj=0, col.main=INK, cex.main=1.15, line=2.2)
mtext("2009 socioeconomic covariates predicting 2012-19 improvement · dashed line = reliability ceiling",
      side=3, adj=0, line=.8, col=INK2, cex=.85)
par(new=TRUE)
plot(CV$medpop, CV$pc, type="l", log="x", col=ORG, lwd=2.5, lty=1, axes=FALSE, xlab="", ylab="",
     ylim=c(0,144))
axis(4, at=seq(0,100,25), col=GRID, col.axis=ORG, cex.axis=.8, tcl=-.25)
mtext("% of the ceiling captured", side=4, line=2.6, col=ORG, cex=.85)
legend("topleft", legend=c("out-of-sample R²","reliability ceiling","% of ceiling captured"),
       col=c(BLU,INK2,ORG), lwd=c(4,2,2.5), lty=c(1,2,1), bty="n", cex=.85, text.col=INK)
dev.off()

## ===========================================================================
## (c) FIG 16 -- what the deliverable does, by county size
## ===========================================================================
cat("building fig16: deliverable performance\n")
M <- sapply(levels(D$eq), function(q) { ix <- which(D$eq==q)
  c(flat=rm2(rep(natmean,nrow(D)),ix), own=rm2(D$improv*0+natmean,ix),
    deliv=rm2(D$MI_nested,ix)) })
op("analysis/RESEARCH_F4_deliverable_value.png", 1250, 820)
par(mar=c(5,5.5,5,2), bg=SUR)
bp <- barplot(M[c("flat","deliv"),], beside=TRUE, col=c(YEL,BLU), border=SUR,
              space=c(0,.9), ylim=c(0,max(M)*1.2), axes=FALSE, names.arg=rep("",4),
              ylab="RMSE vs realised 2012-19 improvement", col.lab=INK2, cex.lab=.95)
ax(2)
axis(1, at=colMeans(bp), labels=c("smallest 25%","2nd quartile","3rd quartile","largest 25%"),
     col=GRID, col.axis=INK, cex.axis=.9, tcl=0)
for (j in 1:4) for (i in 1:2)
  text(bp[i,j], M[c("flat","deliv")[i],j], sprintf("%.2f", M[c("flat","deliv")[i],j]),
       pos=3, cex=.78, col=INK, xpd=NA)
text(bp[2,4], M["deliv",4]*.5, sprintf("-%.0f%%", GAIN["Q4 large"]), col="white", font=2, cex=1.1)
legend("topright", legend=c("all-county baseline","structural assumption (nested CV)"),
       fill=c(YEL,BLU), border=SUR, bty="n", cex=.9, text.col=INK)
title("The assumption adds value only where value exists",
      adj=0, col.main=INK, cex.main=1.15, line=2.2)
mtext("in the smallest three quartiles it correctly declines to differentiate counties",
      side=3, adj=0, line=.8, col=INK2, cex=.85)
dev.off()

## ===========================================================================
## (d) FIG 17 -- the map, rebuilt around lambda
## ===========================================================================
cat("building fig17: credibility map\n")
data(county.fips)
poly <- map("county", plot=FALSE, fill=TRUE)
pf <- county.fips$fips[match(poly$names, county.fips$polyname)]
lv <- D$lambda[match(pf, D$fips)]
brk <- c(-Inf,.001,.05,.15,.30,.50,.70,.90,Inf)
idx <- cut(lv, brk, labels=FALSE)
ramp <- SEQ[round(seq(1,length(SEQ),length.out=length(brk)-1))]
op("analysis/RESEARCH_F3_map_credibility.png", 1500, 950)
par(mar=c(1,1,4.5,1), bg=SUR)
map("county", fill=TRUE, col=ifelse(is.na(idx),"#efeeea",ramp[idx]), border=NA,
    resolution=0, lty=1, projection="albers", par=c(29.5,45.5))
map("state", add=TRUE, col=SUR, lwd=.8, projection="albers", par=c(29.5,45.5))
title("How much of a county's socioeconomic profile should its improvement assumption use?",
      adj=0, col.main=INK, cex.main=1.12)
mtext("credibility weight λ · darker = lean on structure · palest = use the all-county mean · grey = no estimate",
      side=3, adj=0, line=.4, col=INK2, cex=.85)
legend("bottomright", legend=c("0 (all-county mean)","0.001-0.05","0.05-0.15","0.15-0.30",
       "0.30-0.50","0.50-0.70","0.70-0.90","> 0.90"), fill=ramp, border=SUR, bty="n",
       cex=.8, text.col=INK, title="λ")
dev.off()

saveRDS(list(CV=CV, GAIN=GAIN, D=D), "analysis/final_figures.rds")
cat("\nretiring superseded figures\n")
for (f in c("fig9_persistence.png","fig11_z_correction.png","fig13_map_z.png","fig12_rmse_by_size.png"))
  if (file.exists(file.path("analysis",f)))
    file.rename(file.path("analysis",f), file.path("analysis", paste0("SUPERSEDED_",f)))
cat("done\n")
