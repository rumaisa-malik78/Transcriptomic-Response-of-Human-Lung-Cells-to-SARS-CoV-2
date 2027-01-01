"""SARS-CoV-2 vs mock in Calu-3 lung cells (GSE147507): limma-voom pipeline in NumPy/SciPy."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats, special

for d in ("figures", "results"):
    __import__("os").makedirs(d, exist_ok=True)
raw = pd.read_csv("data/GSE147507_RawReadCounts_Human_tsv.gz", sep="\t", index_col=0, compression="gzip")
cols = [c for c in raw.columns if c.startswith("Series7_Calu3")]
counts = raw[cols]
group = np.array(["SARS-CoV-2" if "CoV" in c else "Mock" for c in cols])
names = [c.replace("Series7_Calu3_", "") for c in cols]

# filter: CPM > 1 in at least 3 samples
counts = counts[((counts / counts.sum() * 1e6) > 1).sum(axis=1) >= 3]

# TMM-style library normalisation
def tmm(c):
    p = c / c.sum(0)
    ref = p[:, 0]
    out = []
    for j in range(c.shape[1]):
        ok = (c[:, j] > 0) & (c[:, 0] > 0)
        m = np.log2(p[ok, j] / ref[ok]); a = 0.5 * np.log2(p[ok, j] * ref[ok])
        keep = (m >= np.quantile(m, .3)) & (m <= np.quantile(m, .7)) & (a >= np.quantile(a, .05)) & (a <= np.quantile(a, .95))
        var = (1 - p[ok, j]) / c[ok, j] + (1 - ref[ok]) / c[ok, 0]
        out.append(2 ** (np.sum(m[keep] / var[keep]) / np.sum(1 / var[keep])))
    out = np.array(out)
    return out / np.exp(np.log(out).mean())

C = counts.values.astype(float)
lib = C.sum(0) * tmm(C)
Y = np.log2((C + 0.5) / (lib + 1) * 1e6)          # genes x samples, log2 CPM
X = np.column_stack([np.ones(len(cols)), (group == "SARS-CoV-2").astype(float)])
df_res = X.shape[0] - X.shape[1]

# voom: mean-variance trend -> precision weights
beta = np.linalg.lstsq(X, Y.T, rcond=None)[0]
fit = (X @ beta).T
sx = Y.mean(1) + np.mean(np.log2(lib + 1)) - np.log2(1e6)
sy = np.sqrt(np.sqrt(((Y - fit) ** 2).sum(1) / df_res))
order = np.argsort(sx)
bins = np.array_split(order, 100)
tx = np.array([np.median(sx[b]) for b in bins]); ty = np.array([np.median(sy[b]) for b in bins])
fitted_log_count = fit + np.log2(lib + 1) - np.log2(1e6)
W = np.interp(fitted_log_count, tx, ty) ** -4

# weighted least squares per gene
coef, s2, unscaled = np.empty(len(Y)), np.empty(len(Y)), np.empty(len(Y))
for i in range(len(Y)):
    sw = np.sqrt(W[i]); Xw = X * sw[:, None]; yw = Y[i] * sw
    b = np.linalg.lstsq(Xw, yw, rcond=None)[0]
    coef[i] = b[1]; s2[i] = ((yw - Xw @ b) ** 2).sum() / df_res
    unscaled[i] = np.linalg.inv(Xw.T @ Xw)[1, 1]

# empirical Bayes moderated t (as in limma)
def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y += dif
        if -dif / y < 1e-8: break
    return y

e = np.log(s2) - special.digamma(df_res / 2) + np.log(df_res / 2)
evar = e.var(ddof=1) - special.polygamma(1, df_res / 2)
d0 = 2 * trigamma_inv(evar)
s02 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
post = (d0 * s02 + df_res * s2) / (d0 + df_res)
t = coef / np.sqrt(post * unscaled)
pval = 2 * stats.t.sf(np.abs(t), d0 + df_res)
padj = stats.false_discovery_control(pval)

res = pd.DataFrame({"gene": counts.index, "log2FC": coef, "t": t, "p_value": pval, "adj_p": padj}).sort_values("p_value")
sig = res[(res.adj_p < 0.05) & (res.log2FC.abs() >= 1)]
up, down = sig[sig.log2FC > 0], sig[sig.log2FC < 0]
res.to_csv("results/all_genes.csv", index=False)
sig.to_csv("results/significant_DEGs.csv", index=False)
sig.head(20).to_csv("results/top20_DEGs.csv", index=False)
for lab, part in (("up", up), ("down", down)):
    part.gene.to_csv(f"results/{lab}_genes.txt", index=False, header=False)
print(f"Tested {len(res)} | DEGs {len(sig)} | up {len(up)} | down {len(down)} | prior df {d0:.2f}")
print(sig.head(20)[["gene", "log2FC", "adj_p"]].to_string(index=False))

def save(n):
    plt.savefig(f"figures/{n}.png", dpi=300, bbox_inches="tight"); plt.close("all")

colors = {"Mock": "#2a9d8f", "SARS-CoV-2": "#e76f51"}
# library sizes
plt.figure(figsize=(7, 4))
plt.bar(names, C.sum(0) / 1e6, color=[colors[g] for g in group])
plt.ylabel("Million reads"); plt.title("Library sizes"); plt.xticks(rotation=30, ha="right"); save("1_library_sizes")
# PCA
v = Y[np.argsort(Y.var(1))[-500:]].T; v = v - v.mean(0)
U, S, _ = np.linalg.svd(v, full_matrices=False); pc = U * S; ev = S**2 / (S**2).sum()
plt.figure(figsize=(6, 5))
for g, c in colors.items():
    plt.scatter(*pc[group == g, :2].T, c=c, s=80, label=g)
plt.xlabel(f"PC1 ({ev[0]:.0%})"); plt.ylabel(f"PC2 ({ev[1]:.0%})"); plt.title("PCA of samples"); plt.legend(); save("2_pca")
# volcano
y = -np.log10(res.adj_p)
plt.figure(figsize=(9, 7))
plt.scatter(res.log2FC, y, s=5, c="lightgrey")
for part, c, lab in ((up, "#e76f51", "Up"), (down, "#457b9d", "Down")):
    plt.scatter(part.log2FC, y[part.index], s=7, c=c, label=f"{lab} ({len(part)})")
for k, (i, r) in enumerate(sig.head(20).sort_values("log2FC").iterrows()):
    plt.annotate(r.gene, (r.log2FC, y[i]), xytext=(-4.2 + 2.2 * (k // 10), 12.7 - .26 * (k % 10)), fontsize=8,
                 arrowprops=dict(arrowstyle="-", lw=.3, color="grey"))
for x in (-1, 1): plt.axvline(x, c="k", ls="--", lw=.5)
plt.xlabel("log2 fold change (SARS-CoV-2 / Mock)"); plt.ylabel("-log10 adjusted p"); plt.title("Volcano plot"); plt.legend(); save("3_volcano")
# heatmap
mat = pd.DataFrame(Y, index=counts.index, columns=names).loc[sig.head(50).gene]
sns.clustermap(mat, z_score=0, cmap="vlag", center=0, figsize=(8, 12), yticklabels=True,
               col_colors=pd.Series(group, index=names).map(colors))
save("4_heatmap_top50")

# pathway enrichment (needs internet + gseapy, e.g. in Google Colab)
try:
    import gseapy as gp
    names = ["MSigDB_Hallmark_2020", "KEGG_2021_Human", "GO_Biological_Process_2023"]
    libs = {n: gp.get_library(name=n, organism="Human") for n in names}
    for lab, part in (("up", up), ("down", down)):
        tables = []
        for n, lib in libs.items():
            r = gp.enrich(gene_list=part.gene.tolist(), gene_sets=lib,
                          background=res.gene.tolist(), outdir=None).results
            r["Gene_set"] = n
            tables.append(r)
        r = pd.concat(tables).sort_values("Adjusted P-value")
        r.to_csv(f"results/enrichment_{lab}.csv", index=False)
        top = r[r["Adjusted P-value"] < 0.05].head(10)
        if len(top):
            plt.figure(figsize=(8, 5))
            plt.barh(top.Term[::-1], -np.log10(top["Adjusted P-value"][::-1]))
            plt.xlabel("-log10 adjusted p-value")
            plt.title(f"Pathways: {lab}-regulated genes")
            save(f"5_enrichment_{lab}")
except Exception as ex:
    print("Enrichment skipped:", type(ex).__name__, ex)
