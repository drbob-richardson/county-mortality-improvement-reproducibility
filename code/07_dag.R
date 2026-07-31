suppressMessages(library(dagitty))
# Domain DAG: Treatment U=local unemployment; Outcome M=county mortality.
# Z=Bartik instrument; HC=healthcare (latent); Mig=migration (latent).
g <- dagitty('dag {
  U [exposure]
  M [outcome]
  HC [latent]
  Mig [latent]
  D -> U
  D -> M
  D -> E
  D -> H
  A -> M
  A -> U
  E -> U
  E -> M
  HC -> M
  HC -> U
  Mig -> Wcomp
  Mig -> M
  IndMix -> U
  IndMix -> Z
  Nat -> Z
  Z -> U
  U -> M
  U -> Beh
  U -> Pol
  U -> H
  Beh -> M
  Pol -> M
  H -> M
  M -> Wcomp
}')

cat("================ DAG-BASED IDENTIFICATION ================\n\n")
cat("A) Plain back-door adjustment for U->M (no instrument). Minimal sufficient sets:\n")
print(adjustmentSets(g, exposure="U", outcome="M", type="minimal"))
cat("   HC (healthcare) is LATENT -> if needed, effect NOT identifiable by adjustment.\n")
cat("   That unobserved-confounder gap is exactly why we use the instrument Z.\n\n")

cat("B) Exclusion restriction check: paths Z -> M that do NOT pass through U\n")
pp <- paths(g, from="Z", to="M")
bad <- pp$paths[!grepl("U", pp$paths)]
if(length(bad)==0) cat("   NONE. Z reaches M only via U -> exclusion restriction holds in the DAG.\n\n") else print(bad)

cat("C) Mediators of U->M (must NOT adjust for these to get the TOTAL effect):\n")
desc <- descendants(g,"U"); med <- intersect(desc, c("Beh","Pol","H","Wcomp"))
cat("   ", paste(med, collapse=", "), " (alcohol/drugs, pollution, housing-spillover, composition)\n\n")

cat("D) A few testable conditional independencies implied by the DAG:\n")
print(head(impliedConditionalIndependencies(g), 10))

writeLines(as.character(g), "analysis/dag.dagitty.txt")
cat("\nSaved DAG to analysis/dag.dagitty.txt (paste into dagitty.net).\n")
