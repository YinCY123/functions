# IREA Local — Usage Manual

This manual documents `irea_local.R`, a self-contained set of R functions that
run the **Immune Dictionary / IREA** (Immune Response Enrichment Analysis)
workflow locally.

---

## 1. What the functions do

IREA answers three questions from your transcriptomic data:

1. **Cytokine activity** — which of the 86 reference cytokines best explains
   your gene signature / expression profile?
2. **Cell polarization** — which polarization state does your data most
   resemble?
3. **Cell–cell communication** — is the ligand / receptor for a given cytokine
   expressed in your sample?

There are two input modes and two statistical methods:

| Input mode        | Rank-sum (Wilcoxon)                                                 | Hypergeometric (Fisher's exact)                                             |
| ----------------- | ------------------------------------------------------------------- | --------------------------------------------------------------------------- |
| Gene list (DEGs)  | `GeneSetEnrichmentScore` / `PolarizationGeneSetEnrichmentScore` | `GeneSetEnrichmentHyperTest` / `PolarizationGeneSetEnrichmentHyperTest` |
| Expression matrix | `GetEnrichmentScoreProjection` / `PolarizationProjection`       | (not applicable)                                                            |

---

## 2. Requirements

- **R** (tested on R 4.5.2; any recent version should work).
- The **`openxlsx`** package (for reading reference `.xlsx` tables):
  ```r
  install.packages("openxlsx")
  ```
- The **reference data files** (see §6). These are *not* in the repository —
  they are the deployed `dataFiles/` directory of the app. Without them you can
  still run everything on synthetic data with `run_irea_demo()`.

---

## 3. Quick start

```r
# From the repository root (where irea_local.R lives):
source("irea_local.R")

# 1) Run the whole pipeline on synthetic data (no real data needed):
res <- run_irea_demo()

# 2) Run a single function on real data (point data_dir at the app's
#    "dataFiles/" folder):
degs <- c("Ifng", "Cxcl9", "Cxcl10", "Irf1", "Stat1")
out  <- GeneSetEnrichmentScore(degs, input_celltype = "Macrophage",
                               data_dir = "/path/to/dataFiles")
head(out[order(out$padj), ])
```

---

## 4. Function reference

### 4.1 Gene-list input (a vector of DEGs)

```r
GeneSetEnrichmentScore(degs, input_celltype, species = "mouse",
                       data_dir = "dataFiles")
```

Wilcoxon rank-sum test for **cytokine** enrichment of a gene list.
Returns a `data.frame` (one row per cytokine) with columns
`ES, pval, padj, nlog10_padj, Cytokine, Celltype`; rownames are cytokine names.
`Cytokine` is a factor ordered by significance.

```r
PolarizationGeneSetEnrichmentScore(degs, input_celltype, species = "mouse",
                                   data_dir = "dataFiles")
```

Wilcoxon rank-sum test for **polarization** enrichment of a gene list.
Returns a `data.frame` (one row per polarization state) with columns
`ES, pval, padj, nlog10_padj, Polarization, Celltype`.

```r
GeneSetEnrichmentHyperTest(degs, input_celltype, species = "mouse",
                           data_dir = "dataFiles")
```

Hypergeometric (Fisher's exact) test for **cytokine** enrichment against
pre-computed cytokine signatures. Returns a `data.frame` with columns
`Cytokine, ES, pval, padj, nlog10_padj, Celltype`, sorted by `pval`.

```r
PolarizationGeneSetEnrichmentHyperTest(degs, input_celltype, species = "mouse",
                                       data_dir = "dataFiles")
```

Hypergeometric (Fisher's exact) test for **polarization** enrichment.
Returns a `data.frame` with columns
`Polarization, ES, pval, padj, nlog10_padj, Celltype`.

**Common arguments**

| Argument           | Description                                                                                                                                                                                                                                                         |
| ------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `degs`           | Character vector of differentially expressed gene symbols.                                                                                                                                                                                                          |
| `input_celltype` | One of the reference cell types (see §7).                                                                                                                                                                                                                          |
| `species`        | `"mouse"` (default) or `"human"`. For the rank-sum methods this remaps the reference genes to human orthologues; for the Fisher's-exact methods the reference signature tables are mouse-based and `degs` is not remapped (kept for interface compatibility). |
| `data_dir`       | Directory holding the reference files (see §6).                                                                                                                                                                                                                    |

### 4.2 Expression-matrix input

```r
GetEnrichmentScoreProjection(input_profile, input_celltype,
                             genediff_cutoff = 0.25, species = "mouse",
                             data_dir = "dataFiles")
```

Projects each input sample onto the cytokine reference panel with cosine
similarity, then tests (Wilcoxon) whether projections onto a cytokine's cells
differ from projections onto control (PBS) cells. Returns a `data.frame` with
columns `Sample, Cytokine, pval, ES, padj, Celltype`.

```r
PolarizationProjection(input_profile, input_celltype,
                       genediff_cutoff = 0.25, species = "mouse",
                       data_dir = "dataFiles")
```

Same idea, but projects onto **polarization states**. Returns a `data.frame`
with columns `Sample, Polarization, pval, ES, padj, Celltype`.

**Arguments**

| Argument                  | Description                                                                                                                      |
| ------------------------- | -------------------------------------------------------------------------------------------------------------------------------- |
| `input_profile`         | Numeric matrix, genes (rows) × samples (columns). Rownames = gene symbols; colnames = sample names.                             |
| `genediff_cutoff`       | Only genes whose mean expression differs from PBS by more than this threshold are kept (speeds up computation). Default`0.25`. |
| `species`, `data_dir` | As above.                                                                                                                        |

### 4.3 Ligand / receptor annotation

These add columns to an IREA result that already contains a `Cytokine` column.

```r
AddLigandExpression(input_profile, df_irea, threshold = 0.05,
                    species = "mouse", data_dir = "dataFiles")
```

Adds a `LigandExpressed` column (`"Expressed"` / `"NotExpressed"`).

```r
AddReceptorExpression(input_profile, df_irea, threshold = 0.1,
                      species = "mouse", data_dir = "dataFiles")
```

Adds a `ReceptorExpressed` column (`"Expressed"` / `"NotExpressed"`).

`threshold` is the expression cutoff used to call a gene "expressed".

### 4.4 Demo helpers

```r
build_demo_data(dir = NULL, seed = 1, n_genes = 80, n_cells_per_cond = 40)
```

Writes a small synthetic reference dataset (in the exact layout the functions
expect) to `dir` (default: a temp directory) and returns it invisibly.

```r
run_irea_demo(dir = NULL, seed = 1, verbose = TRUE)
```

Builds the demo data, runs every function on it, prints the results, and
returns a named list of all result objects invisibly.

---

## 5. Input formats

**`degs`** — a plain character vector of gene symbols (mouse or human):

```r
degs <- c("Ifng", "Cxcl9", "Cxcl10", "Irf1", "Stat1")
```

**`input_profile`** — a numeric matrix, genes (rows) × samples (columns):

```r
input_profile <- matrix(
  c(2, 2, 6, 3, ...),          # expression values
  nrow = n_genes, ncol = n_samples,
  dimnames = list(gene_names,  # rownames = gene symbols
                  sample_names) # colnames = sample names
)
```

Note: genes in your input that are not present in the reference are silently
ignored (the analysis uses the intersection). If very few genes overlap, the
results will be weak or missing — see §9.

---

## 6. Data directory layout

`data_dir` must contain the following (this is exactly the app's `dataFiles/`
folder):

| File / folder                             | Used by                                                            | Contents                                                                                                  |
| ----------------------------------------- | ------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------------- |
| `ireaData/{celltype}.RDS`               | `GeneSetEnrichmentScore`, `GetEnrichmentScoreProjection`       | `list(RNA_data = genes×cells matrix, Metadata = data.frame(sample = ...), sample = vector)`            |
| `ireaPolarizationData/{celltype}.RDS`   | `PolarizationGeneSetEnrichmentScore`, `PolarizationProjection` | `list(RNA_data, Metadata(sample), Reductions(subcluster))`                                              |
| `irea_cytokine_list.xlsx`               | rank-sum + hyper                                                   | `Cytokine_OriginalName`, `Cytokine_DisplayName`                                                       |
| `ref_homolog_table.RData`               | rank-sum + projection (human)                                      | `GeneSymbol1` (mouse), `GeneSymbol2` (human)                                                          |
| `list_map_subcluster_polarization.xlsx` | polarization methods                                               | `Celltype_subcluster`, `Polarization`                                                                 |
| `SuppTable3_CytokineSignatures.xlsx`    | `GeneSetEnrichmentHyperTest`                                     | one sheet per cell type:`Cytokine_Str`, `Gene`                                                        |
| `SuppTable7_Polarization.xlsx`          | `PolarizationGeneSetEnrichmentHyperTest`                         | one sheet per cell type:`Polarization`, `Gene`                                                        |
| `celltype_list.xlsx`                    | `PolarizationGeneSetEnrichmentHyperTest`                         | `Celltype_OriginalName`, `Celltype_DisplayName`                                                       |
| `ref_expressed_genes_per_celltype.Rda`  | both hyper tests                                                   | `celltype`, `genes_expressed`                                                                         |
| `Fig4a-ExtFig22-gene-protein-map.xlsx`  | `AddLigandExpression`, `AddReceptorExpression`                 | `Cytokine`, `Mouse.gene.symbol`, `Human.gene.symbol`, `Mouse/Human.main.receptor.gene(s)[Note.1]` |

`.RData` / `.Rda` files may be saved with either `saveRDS()` or `save()`; the
functions read both.

---

## 7. Reference cell types

`input_celltype` must be one of:

```
B_cell, T_cell_CD4, T_cell_CD8, T_cell_gd, Treg, NK_cell, ILC,
pDC, cDC1, cDC2, MigDC, Macrophage, Monocyte, Neutrophil, Mast_cell
```

(15 cell types, mirroring `sourceFiles/lig_seurat_data.txt`). If that file is
missing, the built-in default list above is used.

---

## 8. Complete worked example

```r
library(openxlsx)          # optional; the functions use openxlsx:: internally
source("irea_local.R")

## ---- Option A: synthetic data, runs end-to-end with no real files ----
res <- run_irea_demo()     # prints results, returns a list of objects
names(res)                 # gene_score, pol_score, gene_hyper, pol_hyper,
                           # proj, pol_proj, annotated

## ---- Option B: real data ------------------------------------------------
data_dir  <- "/path/to/the/apps/dataFiles"
celltype  <- "Macrophage"

## B1. gene-list input
degs <- c("Ifng", "Cxcl9", "Cxcl10", "Irf1", "Stat1")

cytokine_rank <- GeneSetEnrichmentScore(degs, celltype, data_dir = data_dir)
cytokine_fish <- GeneSetEnrichmentHyperTest(degs, celltype, data_dir = data_dir)

pol_rank <- PolarizationGeneSetEnrichmentScore(degs, celltype, data_dir = data_dir)
pol_fish <- PolarizationGeneSetEnrichmentHyperTest(degs, celltype, data_dir = data_dir)

## B2. expression-matrix input
##     (e.g. read a table and build a genes x samples matrix)
tab <- read.csv("my_expression.csv", row.names = 1)
input_profile <- as.matrix(tab)             # rows = genes, columns = samples

proj     <- GetEnrichmentScoreProjection(input_profile, celltype,
                                         data_dir = data_dir)
pol_proj <- PolarizationProjection(input_profile, celltype, data_dir = data_dir)

## B3. annotate ligand / receptor expression on the projection result
proj <- AddLigandExpression(input_profile, proj, data_dir = data_dir)
proj <- AddReceptorExpression(input_profile, proj, data_dir = data_dir)

## B4. inspect the most significant hits
head(cytokine_rank[order(cytokine_rank$padj), ])
```

---

## 9. Interpreting the results

All result tables share a common set of columns:

| Column                          | Meaning                                                                                                                                                                                                                                              |
| ------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ES`                          | **Enrichment score.** For rank-sum: the mean gene-set score difference vs PBS (control). For Fisher's exact: the fraction of your DEGs overlapping the signature. For projection: the mean difference in cosine-similarity projections vs PBS. |
| `pval`                        | Raw p-value (Wilcoxon rank-sum or Fisher's exact test).                                                                                                                                                                                              |
| `padj`                        | FDR-adjusted p-value (Benjamini–Hochberg).                                                                                                                                                                                                          |
| `nlog10_padj`                 | `-log10(padj + 10e-50)`, capped at 0 — a convenient "significance" scale (larger = more significant).                                                                                                                                             |
| `Cytokine` / `Polarization` | The condition tested.                                                                                                                                                                                                                                |
| `Celltype` / `Sample`       | The reference cell type / input sample.                                                                                                                                                                                                              |

**Rules of thumb:** a hit is interesting when `padj` is small (e.g. < 0.05) and
`ES` is large and positive. For the projection methods, if a cytokine has fewer
than 10 cells (or PBS fewer than 3) the test is skipped and the entry is filled
with `padj = 1`, `ES = 0`.

---

## 10. Notes & limitations

- **Reproducibility.** Each analysis function calls `set.seed(0)` internally, so
  results are deterministic.
- **`species`.** Only the rank-sum / projection methods remap genes
  (mouse→human via `ref_homolog_table.RData`). The Fisher's-exact methods accept
  `species` for interface compatibility but do not remap `degs`.
- **Gene overlap.** Only genes present in the reference are used. If your gene
  list shares few genes with the reference, results will be weak or the
  projection will keep very few genes.
- **Omitted function.** `GetTopGenes()` from the app was not ported: it is not
  exported and has no `return()` statement (it returns `NULL`).
- **Versus the app.** Results match the web app's statistical output. The one
  intentional cleanup: `GetEnrichmentScoreProjection` no longer applies a
  redundant unconditional gene re-mapping that the app performed; this does not
  change the numeric results, only the gene labels.
