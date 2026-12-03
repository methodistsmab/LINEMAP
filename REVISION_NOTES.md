# Revision notes

This source tree contains the code prepared for the manuscript revision.

## Terminology clarification

- For rooted neighbor-joining trees, cumulative branch length from the root to
  a terminal cell is reported as **NJ root-to-tip distance**.
- This quantity is distinct from the **UPGMA first-merge height** used in the
  KP-Tracer analysis.
- `compare_time_lineage()` now returns separately named NJ cell-height,
  NJ root-to-cell, UPGMA first-merge-height, and UPGMA root-to-cell metrics.
  The former `cor_treeHeight_vs_trueDivisions` field remains as a deprecated
  backward-compatible alias.

## Validation

The package source was built and checked with:

```bash
R CMD build .
R CMD check --no-manual --no-build-vignettes LINEMAP_0.1.0.tar.gz
```

The local revision build completed with `Status: OK`.

## Cell-height metric validation

`inst/scripts/validate_cell_height_metrics.R` reproduces a seed-1, 500-h,
200-locus simulation, samples 100 surviving terminal cells, and reconstructs
both NJ and UPGMA trees from the same probability-distance matrix. It writes
the four explicitly named height/distance metrics and their Pearson and
Spearman correlations with the true terminal-cell division counts.

In this single terminal-time simulation, true division counts occupied a narrow
range (12--15). The correlations were directionally consistent with the stated
definitions but modest: approximately -0.14/+0.14 for NJ cell height/root-to-
cell distance and -0.30/+0.30 for UPGMA first-merge height/root-to-cell
distance. These quantities should therefore not be described as precise
single-cell division-count estimators on the basis of this simulation alone.
