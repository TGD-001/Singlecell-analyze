library(Seurat)
library(ggplot2)
library(RColorBrewer)
library(tidyverse)
library(dplyr)
library(tidyr)
library(clustree)
library(presto)
library("loupeR")
library(cowplot)

#整合群居散居数据对象为一个对象

dim_range <- 1:25
resolution_arg = 0.2
k_number <- 30
outfolder <-"./R/R_02.4_Integration/"

G_sc <- readRDS("/histor/wangxh/tangguodong/singlecell/data/G_sample9/R/R_02_Integration/integration_clean2_SCT_CCA.rds")
S_sc <- readRDS("/histor/wangxh/tangguodong/singlecell/data/S_samble9_cellranger/R/R_02_Integration/integration_clean_SCT_CCA.rds")

DefaultAssay(G_sc) <- "RNA"
DefaultAssay(S_sc) <- "RNA"

G_sc$type <- "G"
S_sc$type <- "S"

G_list <- SplitObject(G_sc, split.by = "orig.ident")
S_list <- SplitObject(S_sc, split.by = "orig.ident")

sample_matrix_list <- c(G_list, S_list)

object.combined <- merge(sample_matrix_list[[1]], y = sample_matrix_list[-1], project = "IFM")

#查看整合后的数据
str(object.combined)
head(object.combined@meta.data)
dim(object.combined)

object.combined <- SCTransform(object.combined)
object.combined <- RunPCA(object.combined)

object.combined <- IntegrateLayers(object.combined, method = CCAIntegration, normalization.method = "SCT", verbose = FALSE)

# PCA选择的量化指标（类似右图分析）
pc_variance <- object.combined@reductions$pca@stdev^2 / sum(object.combined@reductions$pca@stdev^2) * 100
cumulative_variance <- cumsum(pc_variance)
threshold <- 80
pc_num <- which(cumulative_variance >= threshold)[1]
cat("整合数据累计方差解释比例达到", threshold, "%时，应选择前", pc_num, "个主成分。\n")
print(data.frame(PC = 1:length(cumulative_variance), 累计方差解释比例 = cumulative_variance))

#肘形图
pdf(paste0(outfolder, "integrate_ElbowPlot.pdf"), width = 20, height = 10)
p<-ElbowPlot(object.combined, ndims = 30)
print(p)
dev.off()

object.combined <- FindNeighbors(object.combined, reduction = "integrated.dr", dims = dim_range, k.param = k_number)

#聚类树
for (res in c(0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.5, 1.8, 2)) {
  object.combined <- FindClusters(object.combined, graph.name = "SCT_snn", resolution = res, algorithm = 1)
  }
p2_tree <- clustree(object.combined@meta.data,  prefix = "SCT_snn_res.")
pdf(paste0(outfolder, "integration_tree.pdf"), width = 12, height = 10)
print(p2_tree)
dev.off()

object.combined <- FindClusters(object.combined, resolution = resolution_arg)
object.combined <- RunUMAP(object.combined, dims = dim_range, reduction = "integrated.dr")

object.combined <- RunTSNE(object.combined, dims = dim_range, reduction = "integrated.dr")

#各质控指标UMAP分布情况
p <- FeaturePlot(object = object.combined, features = c("nCount_RNA", "nFeature_RNA","percent.mt"), ncol = 2, pt.size = 0.5)
ggsave(filename = paste0(outfolder,"Combined_UMI_percent.mt.pdf"), plot = p, width = 12, height = 10)

#添加分组信息，根据样本命名更改
object.combined$group <- sub("_.*", "", object.combined@meta.data$orig.ident)

pdf(paste0(outfolder, "Dimplot_group_SCT_CCA.pdf"), width = 30, height = 15)
p1 <- DimPlot(object.combined, reduction = "umap", group.by = "orig.ident", pt.size = 1)+ggtitle("UMAP Post Integration")
p2 <- DimPlot(object.combined, reduction = "umap", label = TRUE, pt.size = 1) +ggtitle("UMAP Integration")
p1 + p2
dev.off()

pdf(paste0(outfolder, "Dimplot_split_SCT_CCA.pdf"), width = 20, height = 10)
DimPlot(object.combined, reduction = "umap", label=TRUE, split.by = "orig.ident", ncol = 3, pt.size = 1)+
theme(plot.title = element_text(size = 70), axis.title = element_text(size = 20))
dev.off()

saveRDS(object.combined, file = paste0(outfolder, "GS_integration_SCT_CCA.rds"))

keep <- c("object.combined", "outfolder")
rm(list = setdiff(ls(), keep))
create_loupe_from_seurat(object.combined ,output_dir=outfolder,output_name=paste0("GS_integration",".cloupe"))



