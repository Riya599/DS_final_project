# ===================== SETUP =======================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(nichenetr)
  library(ggplot2)
  library(pheatmap)
  library(igraph)
  library(ggraph)
  library(ggalluvial)
  library(scales)
  library(circlize)   
  
})

# ===================== CONFIG =======================
dataDir   <- "C:/Users/astha/Downloads/ovarian_zheng/ovarian_zheng"
inSeurat  <- file.path(dataDir, "output", "seurat_processed_Zheng_OV.rds")
nichenet_dir <- file.path(dataDir, "nichenet_data")
outDir    <- file.path(dataDir, "expression_based_cc_senders_all__receivers_M07_M10")
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

# ---------------- APPEARANCE ----------------
pal_receiver <- c("M07_Macro-EREG" = "#E45756", "M10_Macro-C1QA" = "#4C97D8")
base_white <- function(size = 13) {
  theme_minimal(base_size = size) +
    theme(plot.background  = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          legend.background= element_rect(fill = "white", colour = NA),
          legend.key       = element_rect(fill = "white", colour = NA))
}

# ===================== LOAD DATA ====================
seu <- readRDS(inSeurat)
DefaultAssay(seu) <- "RNA"
seu <- subset(seu, subset = Groups == "Primary Tumor")

# identities available
Idents(seu) <- seu$maintypes_3

# Load NicheNet ligand-receptor network
lr_network <- readRDS(file.path(nichenet_dir, "lr_network.rds")) %>%
  dplyr::rename(ligand = from, receptor = to)

# ===================== EXPRESSED GENES ====================
get_expressed_genes <- function(cells, seurat_obj, pct = 0.10) {
  if (length(cells) == 0) return(character(0))
  m <- GetAssayData(seurat_obj, slot = "data")
  expr_pct <- Matrix::rowMeans(m[, cells, drop = FALSE] > 0)
  names(expr_pct[expr_pct >= pct])
}

# ===================== DEFINE SENDERS/RECEIVERS ====================

sender_groups <- sort(unique(seu$maintypes_3))

# Receivers: exactly these two macrophage states (Annotation)
receiver_annos <- c("M07_Macro-EREG", "M10_Macro-C1QA")

# Colour palette for sender cell types (distinct hues)
pal_senders <- setNames(
  scales::hue_pal(l = 70, c = 100)(length(sender_groups)),
  sender_groups
)

#both receiver annotations must exist
missing_receivers <- setdiff(receiver_annos, unique(seu$Annotation))
if (length(missing_receivers) > 0) {
  stop("These receiver annotations were not found in 'seu$Annotation': ",
       paste(missing_receivers, collapse = ", "))
}

# ===================== BUILD INTERACTION TABLE ====================
all_interactions <- list()

for (sender_grp in sender_groups) {
  sender_cells <- colnames(seu)[seu$maintypes_3 == sender_grp]
  sender_genes <- get_expressed_genes(sender_cells, seu, pct = 0.10)
  if (length(sender_genes) == 0) next
  for (receiver_anno in receiver_annos) {
    receiver_cells <- colnames(seu)[seu$Annotation == receiver_anno]
    receiver_genes <- get_expressed_genes(receiver_cells, seu, pct = 0.10)
    if (length(receiver_genes) == 0) next
    interactions <- lr_network %>%
      dplyr::filter(ligand %in% sender_genes, receptor %in% receiver_genes) %>%
      dplyr::mutate(sender = sender_grp, receiver = receiver_anno)
    all_interactions[[paste(sender_grp, receiver_anno, sep = "__")]] <- interactions
  }
}

interaction_df <- dplyr::bind_rows(all_interactions)

# ===================== SUMMARIZE COMMUNICATION ====================
summary_df <- interaction_df %>%
  dplyr::group_by(sender, receiver) %>%
  dplyr::summarise(n_interactions = dplyr::n(), .groups = "drop") %>%
  dplyr::arrange(sender, dplyr::desc(n_interactions))

# write CSVs
readr::write_csv(interaction_df, file.path(outDir, "all_interactions.csv"))
readr::write_csv(summary_df,    file.path(outDir, "communication_summary.csv"))

# ===================== CHORD: Sender ↔ Receiver =====================
# counts already in summary_df: sender, receiver, n_interactions
ch_df <- summary_df %>% dplyr::rename(n = n_interactions) %>% dplyr::filter(n > 0)

# colors for all groups appearing on the ring
grp_levels <- unique(c(ch_df$sender, ch_df$receiver))
col_map <- c(pal_senders, pal_receiver)
ring_cols <- col_map[match(grp_levels, names(col_map))]
ring_cols[is.na(ring_cols)] <- "#B3B3B3"  # fallback
names(ring_cols) <- grp_levels

png(file.path(outDir, "00_chord_sender_receiver.png"), width = 1600, height = 1600, res = 200, bg = "white")
circos.clear()
circos.par(gap.after = rep(2, length(grp_levels)))
chordDiagram(
  x = ch_df %>% dplyr::select(sender, receiver, n),
  directional = 0, transparency = 0.25,
  grid.col = ring_cols, annotationTrack = c("name","grid")
)
title("Sender ↔ Receiver (chord)")
dev.off()


# ===================== HEATMAP (senders × 2 receivers) ====================
heat <- summary_df %>%
  tidyr::pivot_wider(names_from = receiver, values_from = n_interactions, values_fill = 0) %>%
  dplyr::arrange(sender)

mat <- as.matrix(heat[, -1, drop = FALSE]); rownames(mat) <- heat$sender

png(file.path(outDir, "01_heatmap_senderXtwo_receivers.png"), width = 1100, height = 700)
par(bg = "white")
pheatmap::pheatmap(
  mat,
  color           = colorRampPalette(c("#FFFFFF", "#EAF2FB", "#BFD6F1", "#8CB7E5", "#5A99DA"))(140),
  cluster_rows    = TRUE,
  cluster_cols    = FALSE,
  border_color    = NA,
  display_numbers = TRUE,
  number_color    = "#222",
  main            = "Expression-based communication: ALL senders → {M07, M10}",
  angle_col       = 0
)
dev.off()

# ===================== TOP PAIRS BAR (stack both receivers) ====================
TopN <- min(12, nrow(summary_df))
bars <- summary_df %>%
  dplyr::arrange(dplyr::desc(n_interactions)) %>%
  dplyr::slice_head(n = TopN) %>%
  dplyr::mutate(pair = paste0(sender, " \u2192 ", receiver))

p_bar <- ggplot(bars, aes(x = reorder(pair, n_interactions), y = n_interactions, fill = receiver)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = pal_receiver) +
  coord_flip() +
  base_white(14) +
  labs(x = "Sender \u2192 Receiver", y = "# LR links",
       title = paste0("Top ", TopN, " sender\u2192receiver pairs (receivers = M07/M10)"))
ggsave(file.path(outDir, "02_top_pairs_bar.png"), p_bar, width = 11, height = 7.2, dpi = 240, bg = "white")

# ===================== NETWORK (senders → M07 / M10) ====================
if (nrow(summary_df) > 0) {
  edges <- summary_df
  # scale widths
  rng <- range(edges$n_interactions)
  edges$w_plot <- if (diff(rng) == 0) 3 else scales::rescale(edges$n_interactions, to = c(2, 8))
  # build graph from just endpoints, then attach attributes explicitly
  g <- igraph::graph_from_data_frame(
    d = edges[, c("sender","receiver")], directed = TRUE
  )
  # ensure the edge order matches to attach attributes safely
  edf <- igraph::as_data_frame(g, what = "edges")
  key_g  <- paste(edf$from, edf$to, sep = "||")
  key_df <- paste(edges$sender, edges$receiver, sep = "||")
  match_idx <- match(key_g, key_df)
  if (anyNA(match_idx)) {
    stop("Edge mismatch when attaching attributes. Inspect sender/receiver labels.")
  }
  # attach edge attributes
  E(g)$n_interactions <- edges$n_interactions[match_idx]
  E(g)$w_plot         <- edges$w_plot[match_idx]
  E(g)$receiver_lab   <- edges$receiver[match_idx]  # avoid name clash with vertex attr
  set.seed(10)
  p_net <- ggraph(g, layout = "fr") +
    geom_edge_link(aes(edge_width = w_plot, edge_colour = receiver_lab),
                   arrow   = arrow(length = unit(3.5, 'mm')),
                   end_cap = circle(2.8, 'mm'),
                   alpha   = 0.9, show.legend = TRUE) +
    scale_edge_colour_manual(values = c("M07_Macro-EREG" = "#E45756",
                                        "M10_Macro-C1QA" = "#4C97D8"),
                             name = "Receiver") +
    geom_node_point(size = 9, colour = "#4C97D8") +
    geom_node_text(aes(label = name), size = 4.6, vjust = -1, colour = "#111") +
    guides(edge_width = "none") +
    theme_minimal(base_size = 14) +
    theme(plot.background  = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA)) +
    labs(title = "ALL senders → M07 / M10 (edge width = # LR links)")
  ggsave(file.path(outDir, "03_network_all_senders_to_M07_M10.png"),
         p_net, width = 10, height = 8, dpi = 240, bg = "white")
}


# ===================== SANKEY: Sender → Receiver (colored senders) =====================
# long format for ggalluvial
df_long <- summary_df %>%
  dplyr::mutate(alluvium_id = dplyr::row_number()) %>%
  dplyr::transmute(
    alluvium_id,
    Sender   = sender,
    Receiver = receiver,
    value    = n_interactions
  ) %>%
  tidyr::pivot_longer(
    cols = c(Sender, Receiver),
    names_to = "stage", values_to = "node"
  ) %>%
  dplyr::mutate(
    stage   = factor(stage, levels = c("Sender","Receiver")),
    # color by the actual group name (sender names use pal_senders, receiver names use pal_receiver)
    fill_key = node
  )

# merge palettes (senders + receivers)
fills <- c(pal_senders, pal_receiver)
fills <- fills[names(fills) %in% unique(df_long$fill_key)]

p_sankey_colored <- ggplot(
  df_long,
  aes(x = stage, stratum = node, alluvium = alluvium_id, y = value, fill = fill_key)
) +
  geom_flow(stat = "alluvium", lode.guidance = "forward", alpha = 0.55, colour = "#D0D7E3") +
  geom_stratum(colour = "#678FBC") +
  scale_fill_manual(values = fills, breaks = names(fills), name = NULL) +
  scale_x_discrete(limits = c("Sender","Receiver"), expand = c(0.15, 0.05)) +
  base_white(13) +
  labs(title = "Sankey: ALL senders → {M07, M10}", x = NULL, y = "# LR links")

ggsave(file.path(outDir, "04_sankey_all_senders_to_M07_M10_COLORED_SENDERS.png"),
       p_sankey_colored, width = 14, height = 7.2, dpi = 240, bg = "white")

cat("Done. Files written to:\n", outDir, "\n")