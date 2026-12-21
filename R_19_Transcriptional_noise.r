library(Seurat)
library(tidyverse)
library(qs)
library(DropletUtils)
library(ggpubr)
library(patchwork)

outfolder <-"./R/R_01_GS_combin/"

cell_count <- 300    # 每个分组最多300个细胞核
Target_UMI <- 5000           # downsample目标UMI，根据你的数据调整
N_bin <- 10                  # 表达量分箱数量
PCT_LOW_CV_GENE <- 0.10      # 每个bin取CV最低10%基因

results_list <- list() # 存储各细胞类型的异质性结果
# 初始化一个空列表，用来存放所有图
plot_list <- list()


seurat_obj <- qread("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_01_GS_combin/G&S_integration_annotation.qs")

seurat_obj$group <- as.factor(seurat_obj$group)
seurat_obj$new_celltype <- as.factor(seurat_obj$new_celltype)

# 获取所有细胞类型
celltypes <- levels(seurat_obj$new_celltype)
# 获取所有年龄组 (如 G14 等，按需修改)
age_groups <- levels(seurat_obj$group)

set.seed(1234)

for (subcell in celltypes) {
  ct_cells <- colnames(seurat_obj)[seurat_obj$new_celltype == subcell]
  ct_obj <- subset(seurat_obj, cells = ct_cells)
  sampled_cells <- c()

  for (ag in age_groups) {
    ag_cells <- colnames(ct_obj)[ct_obj$group == ag]
    if (length(ag_cells) > cell_count) {
      sampled_cells <- c(sampled_cells, sample(ag_cells, cell_count))
    } else {
      sampled_cells <- c(sampled_cells, ag_cells)
    }
  }
  ct_obj_ds <- ct_obj[, sampled_cells]

  DefaultAssay(ct_obj_ds) <- "SCT"
  expr_mat <- GetAssayData(ct_obj_ds, slot = "counts")
  ds_mat <- DropletUtils::downsampleMatrix(expr_mat, prop = Target_UMI/colSums(expr_mat))

  # 过滤掉全行为0的基因
  ds_mat <- ds_mat[rowSums(ds_mat) > 0, ]

  # 3.计算每个基因 mean_expr 和 CV=sd/mean
    gene_mean <- rowMeans(ds_mat)
    gene_sd <- apply(ds_mat, 1, sd)
    gene_cv <- gene_sd / gene_mean

    gene_stats <- tibble(
      gene = names(gene_mean),
      mean_expr = gene_mean,
      cv = gene_cv
    ) %>% filter(mean_expr > 0)

  
  # 4.按照mean_expr排序切10个bin
    gene_stats <- gene_stats %>%
      arrange(mean_expr) %>%
      mutate(bin = ntile(mean_expr, n = N_BIN))

    # 每个bin内部，取cv最小10%的基因
    selected_genes <- gene_stats %>%
      group_by(bin) %>%
      slice_min(cv, prop = PCT_LOW_CV_GENE) %>%
      pull(gene)

    # 取出筛选后的基因表达矩阵
    mat_sub <- ds_mat[selected_genes, , drop = FALSE]
  
   # 5.计算细胞间欧氏距离 dist：行=细胞
    # t()：转置为 cell × gene
    euclid_dist <- dist(t(as.matrix(mat_sub)), method = "euclidean")

    ## 文献没有明确：每个细胞的异质性score = 该细胞到本组所有细胞的平均距离
    dist_mat <- as.matrix(euclid_dist)
    cell_het_score <- apply(dist_mat, 1, mean)

  out_tbl <- tibble(
      cell_id = names(cell_het_score),
      cell_type = ct,
      transcriptional_het_score = cell_het_score
    ) %>% mutate(age_group = str_sub(cell_id,1,3))
  
  result_list[[length(result_list)+1]] <- out_tbl
  
  p <- ggplot(out_tbl, aes(x = age_group, y = transcriptional_het_score, fill = age_group)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.7) +
  geom_boxplot(width = 0.15, outlier.size = 0.3) + # 叠加细箱线
  facet_wrap(~cell_type, scales = "free_y", ncol = 3) + # y轴每个细胞类型独立，不同细胞类型分数基线不一样
  theme_bw() +
  labs(x = "Age group", y = "Transcriptional heterogeneity score") +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  scale_fill_brewer(palette = "Set2")

  plot_list[[ct]] <- p
}

combined_plot <- wrap_plots(plot_list, ncol = 4) +
  plot_annotation(title = "AddModuleScore") &  # 用 & 表示对所有子图生效
  theme(
    plot.title = element_text(size = 16, face = "bold"),  # 调整子图标题大小
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.text = element_text(size = 12),  # 缩小图例文字
    legend.title = element_text(size = 12)
  )

ggsave(paste0(outfolder,"Transcriptional_noise.png"), combined_plot, width = 20, height = 18, dpi = 300)

