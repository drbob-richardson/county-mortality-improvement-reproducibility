## 38_reproducibility_bundle.R
## The mortality inputs in spatmort.Rdata include restricted components, so the raw file
## cannot ship. This writes the permitted county-level aggregate bundle. Analyses that
## require annual age-sex-year mortality cells remain source-dependent, as documented
## in the README.
set.seed(20260725)
L  <- readRDS("analysis/level_vs_improvement.rds")$D
FD <- readRDS("analysis/deliverable_final.rds")$D
e  <- new.env(); load("spatmort.Rdata", envir = e)
nm <- unique(get("f_df", envir=e)[, c("fips","county_name","state_abbr","region_name","division_name")])
AC <- readRDS("analysis/adaptive_credibility.rds")
dec <- readRDS("analysis/dec_map.rds")

B <- merge(nm, dec, by="fips", all.y=TRUE)
B <- merge(B, L[, c("fips","level","level_se","improv","improv_se","expo")], by="fips", all.x=TRUE)
B <- merge(B, AC[, c("fips","impA","seA","impB","seB","impC","seC")], by="fips", all.x=TRUE)
names(B)[names(B)=="level"]     <- "level_2012_19"
names(B)[names(B)=="level_se"]  <- "level_2012_19_se"
names(B)[names(B)=="improv"]    <- "improv_2012_19"
names(B)[names(B)=="improv_se"] <- "improv_2012_19_se"
names(B)[names(B)=="impA"] <- "improv_2000_05"; names(B)[names(B)=="seA"] <- "improv_2000_05_se"
names(B)[names(B)=="impB"] <- "improv_2006_11"; names(B)[names(B)=="seB"] <- "improv_2006_11_se"
names(B)[names(B)=="impC"] <- "improv_2012_19_alt"; names(B)[names(B)=="seC"] <- "improv_2012_19_alt_se"
names(B)[names(B)=="expo"] <- "population"
B <- B[order(-B$population), ]
B$fips <- sprintf("%05d", as.integer(B$fips))
write.csv(B, "data/REPRODUCIBILITY_county_derived.csv",
          row.names=FALSE, quote=TRUE)
cat("wrote data/REPRODUCIBILITY_county_derived.csv:",
    nrow(B), "counties,", ncol(B), "columns\n")
cat(paste(" ", names(B), collapse="\n"), "\n")
