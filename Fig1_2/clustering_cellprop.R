#Load libraries
library(Seurat)
library(SeuratDisk)
library(dplyr)
library(ggplot2)
library(speckle)
library(limma)
library(reticulate)
library(monocle3)
library(ggridges)
library(ggrepel)
library(stringr)
library(dplyr)
library(tidyr)
library(purrr)

#Set working directory
setwd("/project/Neuroinformatics_Core/Chahrour_lab/s217793/IGVF/TF")
scObj <- readRDS(file="/project/Neuroinformatics_Core/Chahrour_lab/s217793/IGVF/TF/manuscript_analysis/data/V0_TF_Perturbseq_full_neurons_sgRNACells_filtered_w_embedding_all_clones_removed.rds")

#Visualize OG clustering
Idents(scObj)<-"louvain"
p<- DimPlot(scObj, reduction = "UMAP", label=TRUE, raster=FALSE)
p
p<- DimPlot(scObj, reduction = "UMAP", label=FALSE, raster=FALSE)+theme(aspect.ratio=1)+xlim(-10,20)+ylim(-10,20)+xlab("UMAP_1")+ylab("UMAP_2")
p
pdf(file="og_umap.pdf")
print(p)
dev.off()

#Merge and rename clusters
metadata<-scObj@meta.data
metadata$merged_clusters <- metadata$louvain
metadata["merged_clusters"][metadata["merged_clusters"] == 2] <- 3
metadata["merged_clusters"][metadata["merged_clusters"] == 7] <- 2
metadata["merged_clusters"][metadata["merged_clusters"] == 6] <- 2
metadata["merged_clusters"][metadata["merged_clusters"] == 4] <- 2
metadata["merged_clusters"][metadata["merged_clusters"] == 0] <- 2
metadata["merged_clusters"][metadata["merged_clusters"] == 5] <- 1
metadata["merged_clusters"][metadata["merged_clusters"] == 8] <- 1
scObj@meta.data<-metadata
clusters <- metadata %>% group_by(merged_clusters) %>% tally()

#Visualize merged clustering
Idents(scObj)<-"merged_clusters"
levels(scObj) <- c("1","2","3")
our_colors=c("#118941","steelblue","#D55E00")
p<- DimPlot(scObj, reduction = "UMAP", label=FALSE, raster=FALSE,cols=our_colors)+theme(aspect.ratio=1)+xlim(-10,20)+ylim(-10,20)+xlab("UMAP_1")+ylab("UMAP_2")
p
pdf(file="merged_umap.pdf")
print(p)
dev.off()

#Visualize markers used in setting identity
f_cortex<-c("PAX6","OTX2","DCX","TUBB3")
levels(scObj) <- c("1","2","3")
p<-DotPlot(scObj, features=f_cortex, dot.min=0.1,cols=c("gray95", "purple")) + theme(axis.text.x = element_text(angle = 90, hjust=1))
p
pdf(file="merged_dotplot.pdf")
print(p)
dev.off()
p<-FeaturePlot(scObj, features=f_cortex)& WhiteBackground() & theme(aspect.ratio=1) &xlim(-10,20)&ylim(-10,20) &xlab("UMAP_1")&ylab("UMAP_2")
p
pdf(file="merged_featureplot.pdf")
print(p)
dev.off()

#Read in the gRNA dataframe
pd <- import("pandas")
df <- pd$read_pickle("/project/shared/gcrb_igvf/data/shared/TF_Perturbseq_full_neurons/ashlesha/aggr_combined_df_full_clones_removed.pkl")
df <- t(df)

#Read in the gRNA annotations
annotation <- read.csv(file="/project/shared/gcrb_igvf/data/shared/TF_Perturbseq_full_neurons/ashlesha/sgRNA_index_v1.csv",sep="\t")
source <- annotation

##cell proportion
metadata <- scObj@meta.data
cells <- rownames(scObj@meta.data)

#add library variable for cell prop stratification
lib_map <- setNames(
  paste0("Lib", 1:24),  
  1:24                   
)

meta_base <- scObj@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  mutate(
    lib_num = str_extract(cell_id, "(?<=-)\\d+"),
    library = lib_map[lib_num]
  ) %>%
  select(-lib_num) 

#Extract non-targeting control (NTC) cells directly from df matrix
ntc_guides <- annotation[annotation$gene_target == "non-targeting", 1] 
ntc_matrix <- df[, colnames(df) %in% ntc_guides, drop = FALSE]
ntc_cells <- rownames(ntc_matrix)[rowSums(ntc_matrix) > 0]

#Unique target genes (excluding NTC)
genes <- unique(annotation$gene_target)
genes <- setdiff(genes, c("non-targeting")) 

#Unique clusters
clusters <- unique(meta_base$merged_clusters)


#CMH Test Loop (Iterating over target genes and clusters)
cmh_results <- map_dfr(genes, function(roi) {
  
  #Identify guides matching the current target gene
  guides <- annotation[annotation$gene_target == roi, 1]
  
  #Subset guide matrix for this and identify positive cells
  grna_matrix <- df[, colnames(df) %in% guides, drop = FALSE]
  if (is.null(dim(grna_matrix))) return(NULL) # Skip if target not in df
  
  pert_cells <- rownames(grna_matrix)[rowSums(grna_matrix) > 0]
  
  #Filter cells to compare perturbed cells vs. NTC cells
  sub_meta <- meta_base %>%
    filter(cell_id %in% c(pert_cells, ntc_cells)) %>%
    mutate(
      is_pert = factor(
        ifelse(cell_id %in% pert_cells, "Perturbed", "NTC"),
        levels = c("Perturbed", "NTC")
      )
    )
  
  #Skip if we don't have enough cells for either group
  if (sum(sub_meta$is_pert == "Perturbed") < 50) return(NULL)
  
  #Test across each cluster
  map_dfr(clusters, function(cls) {
    
    sub_cluster_meta <- sub_meta %>%
      mutate(
        is_cluster = factor(
          ifelse(merged_clusters == cls, "In_Cluster", "Out_Cluster"),
          levels = c("In_Cluster", "Out_Cluster")
        )
      )
    
    #Construct 3D Contingency Table: [Perturbation Status x Cluster Status x Stratification Factor]
    tab <- table(
      sub_cluster_meta$is_pert,
      sub_cluster_meta$is_cluster,
      sub_cluster_meta$library 
    )
    
    # Run Cochran-Mantel-Haenszel Test
    test_res <- tryCatch({
      res <- mantelhaen.test(tab)
      data.frame(
        target = roi,
        cluster = cls,
        n_pert = length(pert_cells),
        pval = res$p.value,
        odds_ratio = as.numeric(res$estimate),
        log_odds_ratio = log(as.numeric(res$estimate))
      )
    }, error = function(e) {
      # Catches sparse contingency tables (e.g., 0 counts across strata)
      data.frame(
        target = roi,
        cluster = cls,
        n_pert = length(pert_cells),
        pval = NA_real_,
        odds_ratio = NA_real_,
        log_odds_ratio = NA_real_
      )
    })
    
    return(test_res)
  })
})

#Post-Processing & FDR Correction
cmh_results_clean <- cmh_results %>%
  filter(!is.na(pval)) %>%
  mutate(
    padj = p.adjust(pval, method = "BH"),
    log_padj = -log10(padj),
    log_padj_capped = pmin(log_padj, 5), # Caps extreme -log10 p-values at 5 (as in Li et al.)
    signed_log_padj = sign(log_odds_ratio) * log_padj_capped
  )
write.table(cmh_results_clean, file = "cmh_stats_percluster.txt", sep = "\t", quote = FALSE, row.names = FALSE)

#Empirical Permutation Test Against Background
set.seed(42)
n_perms <- 100 # Number of permutations to construct the background null

#Build background log odds ratios across shuffled gRNA labels
null_dist <- map_dfr(1:n_perms, function(i) {
  
  #Permute row names (cells) relative to gRNA matrix
  shuffled_df <- df
  rownames(shuffled_df) <- sample(rownames(df))
  
  #Pick a random set of guides to act as a "pseudo target"
  random_guides <- sample(colnames(shuffled_df), size = 6) # average 6 guides per gene
  pseudo_matrix <- shuffled_df[, random_guides, drop = FALSE]
  pseudo_pert <- rownames(pseudo_matrix)[rowSums(pseudo_matrix) > 0]
  
  #Create null metadata subset
  sub_null <- meta_base %>%
    filter(cell_id %in% c(pseudo_pert, ntc_cells)) %>%
    mutate(is_pert = factor(
      ifelse(cell_id %in% pseudo_pert, "Perturbed", "NTC"),
      levels = c("Perturbed", "NTC") 
    ))
  
  #Skip if insufficient cells in pseudo-target
  if (sum(sub_null$is_pert == "Perturbed") < 10) return(NULL)
  
  #Test across each cluster
  map_dfr(clusters, function(cls) {
    sub_cluster_null <- sub_null %>%
      mutate(is_cluster = factor(
        ifelse(merged_clusters == cls, "In_Cluster", "Out_Cluster"),
        levels = c("In_Cluster", "Out_Cluster") # Col 1 = In_Cluster, Col 2 = Out_Cluster
      ))
    
    tab_null <- table(
      sub_cluster_null$is_pert,
      sub_cluster_null$is_cluster,
      sub_cluster_null$library
    )
    
    tryCatch({
      res <- mantelhaen.test(tab_null)
      data.frame(
        perm_id = i,
        cluster = cls,
        null_log_or = log(as.numeric(res$estimate))
      )
    }, error = function(e) {
      NULL
    })
  })
}, .progress = TRUE) %>%
  filter(!is.na(null_log_or) & !is.infinite(null_log_or))

write.table(null_dist, file="nulldist.txt",sep="\t")

#Summarize background distribution (Mean and SD) per cluster
null_summary <- null_dist %>%
  group_by(cluster) %>%
  summarise(
    null_mean = mean(null_log_or),
    null_sd = sd(null_log_or),
    n_valid_perms = n(),
    .groups = "drop"
  )

#Compare real CMH results against empirical background distribution
cmh_empirical <- cmh_results_clean %>%
  inner_join(null_summary, by = "cluster") %>%
  mutate(
    # Score observed log OR relative to null noise
    t_stat = (log_odds_ratio - null_mean) / null_sd,
    #Two-tailed p-value using t-distribution 
    emp_pval = 2 * pt(-abs(t_stat), df = n_valid_perms - 1),
    #Adjust p-values for FDR
    emp_padj = p.adjust(emp_pval, method = "BH"),
    emp_log_padj = -log10(pmax(emp_padj, 1e-300)),
    signed_emp_log_padj = sign(log_odds_ratio) * pmin(emp_log_padj, 5) # Capped at 5
  )

#Save empirical results
write.table(cmh_empirical, file = "cmh_stats_empirical_filtered.txt", sep = "\t", quote = FALSE, row.names = FALSE)

clusters_order <- c("1", "2", "3")

#Prepare dataset with non-zero p-values and ordered cluster factor
plot_base_df <- cmh_empirical %>%
  mutate(
    cluster = factor(cluster, levels = clusters_order),
    #Floor padj and emp_padj to prevent 0 -> Inf transformation issues
    padj_safe = pmax(padj, 1e-300),
    emp_padj_safe = pmax(emp_padj, 1e-300),
    
    minus_log10_padj = -log10(padj_safe),
    
    #Cap size mapping value at 50 for visualization 
    plot_size_val = pmin(minus_log10_padj, 50),
    
    #Define dual significance
    is_dual_sig = (padj < 0.05 & emp_padj < 0.05)
  )

# Filter hits passing both CMH padj < 0.05 AND Empirical padj < 0.05
dual_hits <- plot_base_df %>%
  filter(is_dual_sig)

# Export dual-filtered hits table
write.table(
  dual_hits, 
  file = "cmh_stats_dual_fdr_filtered.txt", 
  sep = "\t", 
  quote = FALSE, 
  row.names = FALSE
)

# Count how many clusters each target significantly alters (Dual FDR < 0.05)
target_cluster_counts <- dual_hits %>%
  group_by(target) %>%
  summarise(n_sig_clusters = n_distinct(cluster), .groups = "drop")

#generate and save dot plots for specific cluster count groups
plot_stratified_dotplot <- function(data, min_c, max_c, label_suffix, file_prefix) {
  
  # Identify target genes in this specific bin
  selected_targets <- target_cluster_counts %>%
    filter(n_sig_clusters >= min_c & n_sig_clusters <= max_c) %>%
    pull(target)
  
  if (length(selected_targets) == 0) {
    cat(paste0("No target genes found altering ", label_suffix, ".\n"))
    return(NULL)
  }
  
  plot_df <- data %>%
    filter(target %in% selected_targets & is_dual_sig)
  
  p <- ggplot(plot_df, aes(x = cluster, y = target)) +
    geom_point(aes(size = plot_size_val, fill = log_odds_ratio), shape = 21, color = "black") +
    # Color gradient for log odds ratio (Diverging Blue-White-Red)
    scale_fill_gradient2(
      low = "#313695",      # Depleted (Negative log OR)
      mid = "white",        # Neutral
      high = "#a50026",     # Enriched (Positive log OR)
      midpoint = 0,
      name = "Log Odds Ratio"
    ) +
    scale_size_continuous(
      range = c(3, 8),
      name = expression(-log[10]~"(CMH "*padj*")")
    ) +
   
    scale_x_discrete(drop = FALSE) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "bold"),
      axis.text.y = element_text(size = 9, face = "italic"),
      axis.title = element_text(size = 11, face = "bold"),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey92"),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 12)
    ) +
    labs(
      title = paste0("Target Gene Perturbation Hits (Altering ", label_suffix, ")"),
      subtitle = "Filtered for CMH padj < 0.05 & Empirical padj < 0.05",
      x = "Cell Type Cluster",
      y = "Target Gene"
    )
  
  calc_height <- max(4, length(selected_targets) * 0.3)
  ggsave(paste0(file_prefix, ".pdf"), plot = p, width = 8, height = calc_height, limitsize = FALSE)
  ggsave(paste0(file_prefix, ".png"), plot = p, width = 8, height = calc_height, dpi = 300, limitsize = FALSE)
  
  cat(paste0("Saved dot plot for ", label_suffix, " (", length(selected_targets), " targets).\n"))
}

# 1. Plot for targets altering EXACTLY 1 cluster
plot_stratified_dotplot(plot_base_df, 1, 1, "1 Cluster", "dotplot_1_cluster_hits")

# 2. Plot for targets altering EXACTLY 2 clusters
plot_stratified_dotplot(plot_base_df, 2, 2, "2 Clusters", "dotplot_2_cluster_hits")

# 3. Plot for targets altering 3 OR MORE clusters
plot_stratified_dotplot(plot_base_df, 3, Inf, "3+ Clusters", "dotplot_3plus_cluster_hits")


#Volcano Plots Per Cluster (Top 5 Enriched & Top 5 Depleted Labeled)
for (cls in clusters_order) {
  
  cls_data <- plot_base_df %>% 
    filter(cluster == cls) %>%
    mutate(
      # Categorize hits by direction and significance
      significance_cat = case_when(
        is_dual_sig & log_odds_ratio > 0 ~ "Enriched",
        is_dual_sig & log_odds_ratio < 0 ~ "Depleted",
        TRUE ~ "Not Significant"
      ),
      
      significance_cat = factor(
        significance_cat, 
        levels = c("Enriched", "Depleted", "Not Significant")
      )
    )
  
  if (nrow(cls_data) == 0) next
  
  # Select Top 5 Enriched dual hits (smallest padj)
  top_enriched_labels <- cls_data %>%
    filter(significance_cat == "Enriched") %>%
    slice_min(order_by = padj_safe, n = 5, with_ties = FALSE)
  
  # Select Top 5 Depleted dual hits (smallest padj)
  top_depleted_labels <- cls_data %>%
    filter(significance_cat == "Depleted") %>%
    slice_min(order_by = padj_safe, n = 5, with_ties = FALSE)
  
  
  top_labels <- bind_rows(top_enriched_labels, top_depleted_labels)
  
  p_volcano <- ggplot(cls_data, aes(x = log_odds_ratio, y = minus_log10_padj)) +
    
    geom_point(
      aes(color = significance_cat, alpha = significance_cat), 
      size = 2
    ) +
    
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.6) +
    
    scale_color_manual(
      values = c(
        "Enriched" = "#a50026",      # Red
        "Depleted" = "#313695",      # Blue
        "Not Significant" = "grey70" # Grey
      ),
      drop = FALSE
    ) +
    # Opacity mapping
    scale_alpha_manual(
      values = c(
        "Enriched" = 0.9,
        "Depleted" = 0.9,
        "Not Significant" = 0.35
      ),
      drop = FALSE
    ) +
    # Label top 5 enriched + top 5 depleted hits 
    geom_text_repel(
      data = top_labels,
      aes(label = target),
      size = 3.5,
      fontface = "italic",
      max.overlaps = 15,
      box.padding = 0.35,
      point.padding = 0.25,
      segment.color = "grey50",
      segment.size = 0.2
    ) +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 12),
      axis.title = element_text(size = 10, face = "bold"),
      panel.grid.major = element_line(color = "grey92")
    ) +
    labs(
      title = paste0("Volcano Plot: ", cls),
      subtitle = "Red = Enriched, Blue = Depleted | Labeled: Top 5 Enriched & Top 5 Depleted",
      x = "Log Odds Ratio (Depleted < 0 < Enriched)",
      y = expression(-log[10]~"(CMH "*padj*")")
    )
  
  # Clean filename for cluster string
  clean_cls_name <- gsub("[^A-Za-z0-9_]", "_", as.character(cls))
  
  ggsave(paste0("volcano_", clean_cls_name, ".pdf"), plot = p_volcano, width = 6.5, height = 5.5)
  ggsave(paste0("volcano_", clean_cls_name, ".png"), plot = p_volcano, width = 6.5, height = 5.5, dpi = 300)
}

cat("volcano plots generated with top 5 enriched and top 5 depleted hits labeled per cluster.\n")
