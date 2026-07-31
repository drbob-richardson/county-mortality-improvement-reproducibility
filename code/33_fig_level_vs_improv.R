## 33_fig_level_vs_improv.R -- the paper's central exhibit.
## Same covariates, same counties, same 2012-19 window: what predicts the LEVEL and what
## predicts IMPROVEMENT. Palette = validated categorical slots; direct labels on all marks.
SUR<-"#fcfcfb"; INK<-"#0b0b0b"; INK2<-"#52514e"; GRID<-"#e3e2de"
BLU<-"#2a78d6"; ORG<-"#eb6834"
t <- read.csv("analysis/univariate_level_vs_improv.csv")
t <- t[order(abs(t$lvl)), ]
lab <- c(pct_bach="% bachelor's+", med_income="median income", pct_poverty="% in poverty",
  pct_lessHS="% less than HS", pct_mgmt="% management occ", med_mortg="median housing cost",
  pct_prod="% production occ", med_rent="median rent", pct_foreign="% foreign born",
  pct_black="% Black", pct_white="% White", gini="Gini index", pct_hisp="% Hispanic",
  pct_service="% service occ", hh_size="household size", pct_family="% family households",
  pct_alone="% living alone")
png("analysis/fig14_level_vs_improvement.png", width=1400, height=900, res=150, bg=SUR)
par(mar=c(5,14,5,3), bg=SUR)
n <- nrow(t); ys <- seq_len(n)
plot(NA, xlim=c(-.72,.72), ylim=c(.4,n+1.9), axes=FALSE, xlab="correlation with county outcome, 2012-2019",
     ylab="", col.lab=INK2, cex.lab=.95)
abline(v=0, col=INK2, lwd=1.5)
for(v in c(-.6,-.4,-.2,.2,.4,.6)) abline(v=v, col=GRID, lty=3)
for(i in ys){
  segments(0, i+.17, t$lvl[i], i+.17, col=BLU, lwd=7, lend=1)
  segments(0, i-.17, t$imp[i], i-.17, col=ORG, lwd=7, lend=1)
  text(t$lvl[i] + sign(t$lvl[i])*.02, i+.17, sprintf("%+.2f",t$lvl[i]),
       adj=ifelse(t$lvl[i]>0,0,1), col=INK, cex=.7)
}
text(-.72, 2.0, sprintf("every improvement bar is |r| < %.2f", max(abs(t$imp))),
     adj=0, col=ORG, cex=.9, font=2)
axis(1, at=seq(-.6,.6,.2), labels=c("-0.6","-0.4","-0.2","0","+0.2","+0.4","+0.6"),
     col=GRID, col.axis=INK2, cex.axis=.85, tcl=-.25)
axis(2, at=ys, labels=lab[t$cov], las=2, col=GRID, col.axis=INK, cex.axis=.9, tcl=0)
## Keep the zero reference line from showing through the horizontal legend.
rect(-.72, n+.35, .72, n+1.9, col=SUR, border=NA, xpd=NA)
points(-.67, n+1.10, pch=15, col=BLU, cex=1.15, xpd=NA)
text(-.62, n+1.10, "mortality LEVEL", adj=0, col=INK, cex=.95, xpd=NA)
points(.05, n+1.10, pch=15, col=ORG, cex=1.15, xpd=NA)
text(.10, n+1.10, "mortality IMPROVEMENT", adj=0, col=INK, cex=.95, xpd=NA)
title("The same socioeconomic variables that explain where mortality is\nsay almost nothing about where it is going",
      adj=0, col.main=INK, cex.main=1.1, line=1.2)
mtext(sprintf("3,007 counties · identical window and covariates · rank correlation of importances = %+.2f",
      cor(abs(t$lvl),abs(t$imp),method="spearman")), side=3, adj=0, line=.1, col=INK2, cex=.85)
dev.off()
cat("saved analysis/fig14_level_vs_improvement.png\n")
