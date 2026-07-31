import numpy as np, pandas as pd
from causallearn.search.ConstraintBased.PC import pc
from causallearn.search.ConstraintBased.FCI import fci
from causallearn.utils.cit import fisherz

df = pd.read_csv("analysis/within_panel.csv")
cols = list(df.columns)
X = df.values.astype(float)
print(f"data: {X.shape[0]} county-years x {X.shape[1]} vars")
print("vars:", cols)

# ---- PC (assumes causal sufficiency = NO latent confounders) ----
print("\n===== PC algorithm (alpha=0.01, Fisher-z) =====")
cg = pc(X, alpha=0.01, indep_test=fisherz, show_progress=False)
G = cg.G.graph  # adjacency: G[i,j]
def edges_report(G, cols):
    directed=[]; undirected=[]
    n=len(cols)
    for i in range(n):
        for j in range(i+1,n):
            a,b=G[i,j],G[j,i]
            # causal-learn coding: -1 tail, 1 arrowhead
            if a==-1 and b==1: directed.append(f"{cols[i]} -> {cols[j]}")
            elif a==1 and b==-1: directed.append(f"{cols[j]} -> {cols[i]}")
            elif a==-1 and b==-1: undirected.append(f"{cols[i]} -- {cols[j]}")
            elif a==1 and b==1: undirected.append(f"{cols[i]} <-> {cols[j]}")
    return directed, undirected
d,u = edges_report(G, cols)
print(f"directed edges ({len(d)}):"); [print("  ",e) for e in d]
print(f"UNoriented/bidirected edges ({len(u)}):"); [print("  ",e) for e in u]
print("\nEdges touching MORTALITY:")
for e in d+u:
    if "mortality" in e: print("  ",e)

# ---- FCI (allows latent confounders -- the honest one here) ----
print("\n===== FCI algorithm (alpha=0.01) — allows unobserved confounders =====")
gfci, edges = fci(X, independence_test_method=fisherz, alpha=0.01, verbose=False)
print("FCI edges (o-o = unknown both ends; o-> = possible cause; <-> = latent confounder):")
for e in edges:
    s=str(e)
    if "mortality" in s.lower() or "X1" in s:
        print("  ", s)
print("  ...(full list)")
for e in edges: print("   ", str(e))
