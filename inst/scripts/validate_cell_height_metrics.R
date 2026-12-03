library(LINEMAP)

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else "cell_height_metric_validation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

Q <- load_example_Q()
res <- simulate_lineage_tree(
  Q = Q,
  gRNA_num = 200,
  mutation_rate = seq(0.05, 0.25, 0.05),
  recycle_blocks = 40,
  t_max = 500,
  cell_num = 1,
  which = "hg",
  use_full_edges = TRUE,
  keep_alive_only = TRUE,
  set_all_edge_time_to_one = TRUE,
  rename_cells = TRUE,
  plot = FALSE,
  seed = 1
)

sub <- sample_subtrees(res$tree$phy, res$tree$phy1, n_keep = 100, seed = 1)
cells <- sub$keep_tips
sequence <- sequence_from_history(res$sim$history$list_hg[cells])
tabs <- build_pair_loglik_tables(P_or_list = res$prep$Q.list, division = 16)
D <- compute_prob_distance(
  sequence = sequence,
  tabs_list = tabs,
  gRNA.num = ncol(sequence),
  barcode.label = 1,
  add_C0 = TRUE,
  missing_label = "MISSING",
  fast = TRUE,
  show_progress = FALSE
)

tree_nj <- build_tree_from_distance(D, method = "NJ", root_outgroup = "C0",
                                    drop_outgroup = TRUE)
tree_upgma <- build_tree_from_distance(D, method = "UPGMA", root_outgroup = "C0",
                                       drop_outgroup = TRUE)

compare_one <- function(tree, method) {
  out <- lapply(c("pearson", "spearman"), function(cor_method) {
    x <- compare_time_lineage(
      true_tree_time = res$tree$phy,
      true_tree_div = res$tree$phy1,
      pred_tree = tree,
      dist_prob = D,
      true_history = res$tree$history,
      cor_method = cor_method
    )
    metrics <- if (method == "NJ") {
      c(
        cell_height = x$cor_njCellHeight_vs_trueDivisions,
        root_to_cell_distance = x$cor_njRootToCellDistance_vs_trueDivisions
      )
    } else {
      c(
        cell_height = x$cor_upgmaFirstMergeHeight_vs_trueDivisions,
        root_to_cell_distance = x$cor_upgmaRootToCellDistance_vs_trueDivisions
      )
    }
    data.frame(
      reconstruction = method,
      metric = names(metrics),
      correlation_method = cor_method,
      correlation_with_true_divisions = unname(metrics),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, out)
}

summary <- rbind(compare_one(tree_nj, "NJ"), compare_one(tree_upgma, "UPGMA"))
write.csv(summary, file.path(out_dir, "cell_height_metric_correlations.csv"),
          row.names = FALSE)

true_divisions <- vapply(res$tree$history, ncol, integer(1L)) - 1L
nj_result <- compare_time_lineage(
  res$tree$phy, res$tree$phy1, tree_nj, D,
  true_history = res$tree$history, cor_method = "pearson"
)
upgma_result <- compare_time_lineage(
  res$tree$phy, res$tree$phy1, tree_upgma, D,
  true_history = res$tree$history, cor_method = "pearson"
)

plot_data <- rbind(
  data.frame(cell = names(nj_result$nj_cell_height), reconstruction = "NJ",
             metric = "Cell height", value = nj_result$nj_cell_height),
  data.frame(cell = names(nj_result$nj_root_to_cell_distance), reconstruction = "NJ",
             metric = "Root-to-cell distance", value = nj_result$nj_root_to_cell_distance),
  data.frame(cell = names(upgma_result$upgma_first_merge_height), reconstruction = "UPGMA",
             metric = "First-merge cell height", value = upgma_result$upgma_first_merge_height),
  data.frame(cell = names(upgma_result$upgma_root_to_cell_distance), reconstruction = "UPGMA",
             metric = "Root-to-cell distance", value = upgma_result$upgma_root_to_cell_distance)
)
plot_data$true_divisions <- true_divisions[plot_data$cell]
write.csv(plot_data, file.path(out_dir, "cell_height_metric_values.csv"),
          row.names = FALSE)

pdf(file.path(out_dir, "cell_height_metrics_vs_true_divisions.pdf"),
    width = 8, height = 7)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.3, 1))
for (key in unique(interaction(plot_data$reconstruction, plot_data$metric,
                               drop = TRUE, lex.order = TRUE))) {
  z <- plot_data[interaction(plot_data$reconstruction, plot_data$metric,
                             drop = TRUE, lex.order = TRUE) == key, ]
  plot(z$true_divisions, z$value, pch = 16, col = grDevices::adjustcolor("#2C7FB8", .55),
       xlab = "True division count", ylab = unique(z$metric),
       main = paste(unique(z$reconstruction), unique(z$metric)))
  abline(stats::lm(value ~ true_divisions, data = z), col = "#D95F02", lwd = 2)
}
par(op)
dev.off()

print(summary)
