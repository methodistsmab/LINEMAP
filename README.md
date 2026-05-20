# LINEMAP

LINEMAP is an R package for lineage reconstruction from guide-RNA barcode
sequences using transition-matrix-based probabilistic distances.

The quick-start example below focuses on **sgRNA** data. For sgRNA-like barcodes,
LINEMAP can estimate transition matrices directly from terminal barcode
sequences under a single-edit/irreversible model. hgRNA data can be analyzed
with the same downstream reconstruction functions once transition matrices are
provided. Estimating hgRNA transition matrices is a separate step because it
generally requires at least two time points, construction of a mutation-evolution
network, and a Markov-process/MLE estimator. An hgRNA transition-matrix
estimation example is provided separately at
[LINEMAP-data-processing](https://github.com/methodistsmab/LINEMAP-data-processing).
In the simulation example here, when demonstrating the downstream hgRNA workflow,
we use the true transition matrices from the simulation directly.

## Requirements

- R >= 4.0.0
- CRAN packages: **ape**, **expm**, **phangorn**, **dendextend**
- Optional comparison metrics: **TreeDist**, **Quartet**

## Install from GitHub

With [remotes](https://cran.r-project.org/package=remotes):

```r
remotes::install_github("methodistsmab/LINEMAP")
```

## Quick Start: sgRNA Example

### Simulate sgRNA data

```r
library(LINEMAP)

# Load bundled example transition matrix.
Q <- load_example_Q()

# Simulate lineage histories and ground-truth trees.
res <- simulate_lineage_tree(
  Q = Q,
  gRNA_num = 200,
  mutation_rate = seq(0.05, 0.25, 0.05),
  recycle_blocks = 40,
  t_max = 500,
  cell_num = 1,
  which = "sg",
  use_full_edges = TRUE,
  keep_alive_only = TRUE,
  set_all_edge_time_to_one = TRUE,
  rename_cells = TRUE,
  plot = FALSE,
  seed = 1
)

phy <- res$tree$phy    # time-scaled ground-truth tree
phy1 <- res$tree$phy1  # division-scaled ground-truth tree

# Sample a smaller matched subtree for visualization and benchmarking.
sub <- sample_subtrees(
  phy = phy,
  phy1 = phy1,
  n_keep = 30,
  seed = 1
)

plot_time_scaled(sub$phy_sub1)
```

<p align="center">
<img src="https://github.com/methodistsmab/LINEMAP/blob/main/inst/images/output.png?raw=true" width="70%" alt="Sampled division-scaled ground-truth tree">
</p>

### Prepare terminal sgRNA barcode sequences

```r
sample <- sub$keep_tips

# Use sgRNA terminal histories for this example.
sequence <- sequence_from_history(res$sim$history$list_sg[sample])
```

## Reconstruct a LINEMAP Tree

### Step 1: estimate sgRNA transition matrices from the sequence

For sgRNA data, transition matrices can be estimated from terminal barcode state
frequencies. If multiple positions share the same sgRNA design or are expected to
share the same transition process, provide a `groups` vector and LINEMAP will
pool those columns before estimating the shared transition matrix.

```r
# In this simulation, five sgRNA transition patterns are repeated 40 times:
# positions 1-5 use groups 1-5, positions 6-10 use groups 1-5 again, etc.
groups <- rep(seq_len(5), times = 40)

P_list_sgRNA <- estimate_transition_matrices(
  sequence = sequence,
  division = 16,
  groups = groups,
  initial_state = 1,
  missing_values = c(NA, "", "-", "MISSING")
)
```

Technical missing values are excluded from transition-matrix estimation. Missing
observations are handled later by marginalization in the distance dictionary.

### Step 2: build missing-aware distance dictionaries

```r
tabs_list_sgRNA <- build_pair_loglik_tables(
  P_or_list = P_list_sgRNA,
  division = 16,
  idx0 = 1,
  missing_label = "MISSING"
)
```

### Step 3: compute the probability distance matrix

```r
distance.probability.matrix <- compute_prob_distance(
  sequence = sequence,
  tabs_list = tabs_list_sgRNA,
  gRNA.num = ncol(sequence),
  barcode.label = 1,
  add_C0 = TRUE,
  missing_label = "MISSING"
)
```

### Step 4: build the predicted LINEMAP tree

```r
tree.LINEMAP <- build_tree_from_distance(
  distance_matrix = distance.probability.matrix,
  method = "NJ",
  root_outgroup = "C0",
  drop_outgroup = TRUE
)
```

### Steps 1-4 in one wrapper

For sgRNA-like data, the reconstruction steps above can also be run in one call.
When `P_or_list` is not provided, `build_tree_from_sequence()` estimates
transition matrices directly from `sequence` using `estimate_transition_matrices()`.

```r
tree.wrapper <- build_tree_from_sequence(
  sequence = sequence,
  division = 16,
  gRNA.num = ncol(sequence),
  groups = groups,
  initial_state = 1,
  missing_values = c(NA, "", "-", "MISSING"),
  method = "NJ",
  add_C0 = TRUE,
  root_outgroup = "C0",
  drop_outgroup = TRUE,
  missing_label = "MISSING"
)

tree.wrapper$tree
```

## Compare with the Ground-Truth Simulation Tree

### Step 5: compare tree topology

```r
topology.comparison <- compare_tree_topology(
  tree1 = res$tree$phy,
  tree2 = tree.LINEMAP,
  plot_tangle = TRUE,
  main_left = "Ground truth",
  main_right = "Predicted"
)

topology.comparison$similarity_scores
topology.comparison$distance_scores
```

<p align="center">
<img src="https://github.com/methodistsmab/LINEMAP/blob/main/inst/images/tree_comparison.jpg?raw=true" width="70%" alt="Ground-truth and predicted tree comparison">
</p>

### Step 6: compare MRCA and cell-depth relationships

```r
time.lineage.comparison <- compare_time_lineage(
  true_tree_time = res$tree$phy,
  true_tree_div = res$tree$phy1,
  pred_tree = tree.LINEMAP,
  dist_prob = distance.probability.matrix,
  true_history = res$tree$history,
  cor_method = "spearman"
)

time.lineage.comparison
```

### Steps 5-6 in one wrapper

```r
combined.comparison <- compare_reconstructed_tree(
  pred_tree = tree.LINEMAP,
  true_tree = res$tree$phy,
  true_tree_time = res$tree$phy,
  true_tree_div = res$tree$phy1,
  dist_prob = distance.probability.matrix,
  true_history = res$tree$history,
  plot_tangle = FALSE,
  cor_method = "spearman"
)

combined.comparison
```

## Notes for hgRNA Data

The reconstruction workflow downstream of transition matrices is the same for
sgRNA and hgRNA:

```text
P_list -> distance dictionary -> probability distance matrix -> lineage tree
```

However, the transition-matrix estimation step is different. For sgRNA-like
barcodes, LINEMAP can estimate transition matrices from terminal sequence
frequencies using `estimate_transition_matrices()`. For hgRNA data, a single
terminal sequence matrix is generally insufficient: multiple mutation paths can
lead to the same endpoint distribution. hgRNA transition matrices should instead
be estimated from at least two time points and a mutation-evolution network under
an appropriate Markov-process or MLE model. Once those hgRNA transition matrices
are available, they can be passed to the same reconstruction functions via
`P_or_list`.

## Build and Check Locally

```sh
R CMD build LINEMAP
R CMD check --no-manual LINEMAP_0.1.0.tar.gz
```

## Author Metadata

Edit `DESCRIPTION` to set `Authors@R` and the maintainer email before
publishing.
