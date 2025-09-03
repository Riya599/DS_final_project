# ===================== Load Packages =====================
library(Seurat)
library(CellChat)
library(patchwork)
library(ggplot2)
library(ggalluvial)
library(ggvenn)
library(dplyr)

# ===================== Paths =====================
dataDir <- "C:/Users/astha/Downloads/ovarian_zheng/ovarian_zheng/output/cellchat_annotation"
dir.create(dataDir, recursive = TRUE, showWarnings = FALSE)

outDir <- file.path(dataDir, "plots_final")
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)

# ===================== Load Seurat & filtering to Primary Tumour =====================

pt_obj <- subset(seurat_obj, subset = Groups == "Primary Tumor")

# ===================== Build CellChat Object =====================
cellchat <- createCellChat(object = pt_obj, group.by = "Annotation")
CellChatDB <- CellChatDB.human
cellchat@DB <- subsetDB(CellChatDB, search = "Secreted Signaling")

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat)

saveRDS(cellchat, file.path(dataDir, "cellchat_annotation.rds"))

comm <- subsetCommunication(cellchat)
write.csv(comm, file.path(dataDir, "cellchat_annotation_LR_pairs.csv"), row.names = FALSE)

# ============================================================
# 1. Circle Plots (Counts & Weights)
# ============================================================
pdf(file.path(outDir, "circle_counts.pdf"), width = 7, height = 7)
netVisual_circle(cellchat@net$count, vertex.weight = as.numeric(table(cellchat@idents)),
                 weight.scale = TRUE, label.edge = FALSE)
dev.off()

pdf(file.path(outDir, "circle_weights.pdf"), width = 7, height = 7)
netVisual_circle(cellchat@net$weight, vertex.weight = as.numeric(table(cellchat@idents)),
                 weight.scale = TRUE, label.edge = FALSE)
dev.off()

# ============================================================
# 2. Global Heatmaps (Strength & Counts)
# ============================================================
pdf(file.path(outDir, "heatmap_strength.pdf"), width = 8, height = 6)
netVisual_heatmap(cellchat, measure = "weight")
dev.off()

pdf(file.path(outDir, "heatmap_counts.pdf"), width = 8, height = 6)
netVisual_heatmap(cellchat, measure = "count")
dev.off()

# ============================================================
# 3. Global Chord Network
# ============================================================
pdf(file.path(outDir, "chord_global_strength.pdf"), width = 10, height = 10)
netVisual_chord_gene(cellchat, slot.name = "netP", lab.cex = 0.6)
dev.off()

pdf(file.path(outDir, "chord_global_counts.pdf"), width = 10, height = 10)
netVisual_chord_gene(cellchat, slot.name = "net", lab.cex = 0.6)
dev.off()

# ============================================================
# 4. Barplots of Top Pathways
# ============================================================
plot_bar_top_pathways <- function(comm_df, source_cell, outfile, fill_col) {
  df <- comm_df %>%
    filter(source == source_cell & !is.na(pathway_name)) %>%
    count(pathway_name, name = "count") %>%
    arrange(desc(count)) %>%
    slice_head(n = 15)
  
  pdf(outfile, width = 10, height = 7)
  ggplot(df, aes(x = reorder(pathway_name, count), y = count)) +
    geom_bar(stat = "identity", fill = fill_col) +
    coord_flip() +
    labs(x = "Pathway", y = "# Interactions",
         title = paste("Top Pathways from", source_cell)) +
    theme_minimal(base_size = 14)
  dev.off()
}

plot_bar_top_pathways(comm, "M07_Macro-EREG", file.path(outDir, "M07_top_pathways.pdf"), "tomato")
plot_bar_top_pathways(comm, "M10_Macro-C1QA", file.path(outDir, "M10_top_pathways.pdf"), "steelblue")

# ============================================================
# 5. Bubble Plots (Outgoing, Top Pathways)
# ============================================================
make_bubble_plots <- function(cellchat_obj, source_cell, out_pdf, top_n = 5) {
  comm_sub <- subsetCommunication(cellchat_obj)
  top_pathways <- names(sort(table(comm_sub$pathway_name[comm_sub$source == source_cell]),
                             decreasing = TRUE))[1:top_n]
  pdf(out_pdf, width = 10, height = 8)
  netVisual_bubble(cellchat_obj, sources.use = source_cell, signaling = top_pathways, remove.isolate = TRUE)
  dev.off()
}

make_bubble_plots(cellchat, "M07_Macro-EREG", file.path(outDir, "M07_bubble.pdf"))
make_bubble_plots(cellchat, "M10_Macro-C1QA", file.path(outDir, "M10_bubble.pdf"))

# ============================================================
# 6. Chord Plots (Incoming per Pathway)
# ============================================================
make_chord_plots <- function(cellchat_obj, target_cell, out_pdf, top_n = 5) {
  comm_sub <- subsetCommunication(cellchat_obj)
  top_pathways <- names(sort(table(comm_sub$pathway_name[comm_sub$target == target_cell]),
                             decreasing = TRUE))[1:top_n]
  pdf(out_pdf, width = 12, height = 9)
  for (p in top_pathways) {
    netVisual_chord_cell(cellchat_obj, signaling = p, targets.use = target_cell, lab.cex = 0.8)
  }
  dev.off()
}

make_chord_plots(cellchat, "M07_Macro-EREG", file.path(outDir, "M07_incoming_chord.pdf"))
make_chord_plots(cellchat, "M10_Macro-C1QA", file.path(outDir, "M10_incoming_chord.pdf"))

# ============================================================
# 7. Alluvial Plots
# ============================================================
build_alluvial <- function(comm_df, source_cell, filename) {
  df <- comm_df %>%
    filter(source == source_cell & !is.na(ligand)) %>%
    count(source, ligand, target, sort = TRUE) %>%
    slice_head(n = 50)
  
  pdf(file.path(outDir, filename), width = 12, height = 6)
  ggplot(df, aes(axis1 = source, axis2 = ligand, axis3 = target, y = n)) +
    geom_alluvium(aes(fill = ligand), width = 1/6, alpha = 0.8) +
    geom_stratum(width = 1/6, fill = "gray90", color = "black") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
    scale_x_discrete(limits = c("Source", "Ligand", "Target")) +
    ggtitle(paste("Alluvial:", source_cell, "→ Ligands → Targets")) +
    theme_minimal(base_size = 14)
  dev.off()
}

build_alluvial(comm, "M07_Macro-EREG", "M07_alluvial.pdf")
build_alluvial(comm, "M10_Macro-C1QA", "M10_alluvial.pdf")

# ============================================================
# 8. Venn Diagram (Unique Interactions)
# ============================================================
m07_ids <- paste(comm$ligand[comm$source == "M07_Macro-EREG"],
                 comm$target[comm$source == "M07_Macro-EREG"],
                 comm$pathway_name[comm$source == "M07_Macro-EREG"], sep = "_")
m10_ids <- paste(comm$ligand[comm$source == "M10_Macro-C1QA"],
                 comm$target[comm$source == "M10_Macro-C1QA"],
                 comm$pathway_name[comm$source == "M10_Macro-C1QA"], sep = "_")

venn_data <- list(M07 = unique(m07_ids), M10 = unique(m10_ids))

pdf(file.path(outDir, "venn_M07_vs_M10.pdf"), width = 6, height = 6)
ggvenn(venn_data, fill_color = c("tomato", "steelblue"), stroke_size = 0.3, text_size = 5)
dev.off()
