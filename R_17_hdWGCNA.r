library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(tidyverse)
library(cowplot)
library(patchwork)
library(qs)

outfolder <-"./R/R_hdWGCNA/NMJ/"

target_cells <- readRDS("R/R_06_subcell/NMJ_Glial.rds")
p <- DimPlot(target_cells, reduction = "umap", label = TRUE, pt.size = 1)
ggsave(paste0(outfolder, "umap.pdf"), p, width = 12, height = 8)

set.seed(123)
seurat_obj <- SetupForWGCNA(
  target_cells,
  gene_select = "variable",
  wgcna_name = "NMJ"
)

rm(target_cells)
#此脚本每次需要修改的就是构建元细胞和各种图中名字
#构建元细胞,后续分析都在元细胞上运行
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("celltype"), #指定seurat_obj@meta.data中要分组的列
  reduction = 'harmony', # 选择要执行KNN的降维
  k = 25, # 最近邻居参数
  max_shared = 10, # 两个metacell之间共享细胞的最大数目
  ident.group = 'celltype' # 设置metacell安全对象的标识
)

seurat_obj <- NormalizeMetacells(seurat_obj)
#可以分析某1类细胞，也可以分析全部细胞，此处是分析全部细
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = c("NMJ"),
  assay = "RNA",           # 使用的assay
  layer = "data"            # 使用标准化后的表达数据（NormalizeMetacells的结果）
)

#软阈值筛选
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = "unsigned"  # 网络类型：signed/unsigned/signed hybrid
)

plot_list <- PlotSoftPowers(seurat_obj)
p <- wrap_plots(plot_list, ncol = 2)
ggsave(paste0(outfolder, "SoftPowers.pdf"), p, width = 12, height = 8)

power_table <- GetPowerTable(seurat_obj)
head(power_table)

#构建共表达网络
seurat_obj <- ConstructNetwork(
  seurat_obj,
  tom_name = 'NMJ', # name of the topoligical overlap matrix written to disk
  tom_outdir = paste0(outfolder,"TOM"),  
  overwrite_tom = TRUE # 允许覆盖已存在的同名文件
)
#WGCNA树状图
pdf(file = paste0(outfolder, "Dendrogram.pdf"), width = 12, height = 8)
PlotDendrogram(seurat_obj, main='NMJ hdWGCNA Dendrogram')
dev.off()
#拓扑重叠矩阵
TOM <- GetTOM(seurat_obj)
print(TOM[1:7,1:7])

seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))
#计算模块特征基因
seurat_obj <- ModuleEigengenes(
 seurat_obj,
 group.by.vars="group"
)
#协调模特征基因
hMEs <- GetMEs(seurat_obj)

#计算基于特征基因的连接性(kME)
seurat_obj <- ModuleConnectivity(seurat_obj)

# 模块重命名
#seurat_obj <- ResetModuleNames(seurat_obj, new_name = "NMJ")

# 绘制每个模块按kME排序的基因
p <- PlotKMEs(seurat_obj, ncol=5)
ggsave(paste0(outfolder, "PlotKMEs.pdf"), p, width = 12, height = 8)
# 得到枢纽基因
hub_genes <- GetHubGenes(seurat_obj, n_hubs = 25)
head(hub_genes)
write.table(
  x = hub_genes,
  file = paste0(outfolder, "hub_genes.tsv"),
  sep = "\t",       # 制表符分隔
  row.names = FALSE,
  quote = FALSE     # 避免字符列被加引号
)
#计算每个模块前25个枢纽基因的kME得分
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell' # Seurat方法(AddModuleScore)
)
#基因评分UMAP表达图
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='scores', # plot the hub gene scores
  order='shuffle', # order so cells are shuffled
  ucell = TRUE # depending on Seurat vs UCell for gene scoring
)
p <- wrap_plots(plot_list, ncol=5)
ggsave(paste0(outfolder, "genes_scores_umap.pdf"), p, width = 12, height = 8)

#模块基因umap表达图
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs', # plot the hMEs
  order=TRUE # order so the points with highest hMEs are on top
)
p <- wrap_plots(plot_list, ncol=5)
ggsave(paste0(outfolder, "hubgenes_umap.pdf"), p, width = 12, height = 8)

#50genes网络图
ModuleNetworkPlot(
    seurat_obj,
    outdir= paste0(outfolder,"ModuleNetworks"), # new folder name
    n_inner = 10, # number of genes in inner ring
    n_outer = 20, # number of genes in outer ring
    n_conns = Inf, # show all of the connections
    plot_size=c(10,10), # larger plotting area
    vertex.label.cex=1 # font size
)
library(future)
options(future.globals.maxSize = 20 * 1024^3)

#关键基因几何图
pdf(file = paste0(outfolder, "HubGeneNetworkPlot.pdf"), width = 12, height = 8)
HubGeneNetworkPlot(
  seurat_obj,
  n_hubs = 3,
  n_other=2,
  edge_prop = 0.75,
  mods = 'all'
)
dev.off()

#模块相关图
pdf(file = paste0(outfolder, "ModuleCorrelogram.pdf"), width = 12, height = 8)
ModuleCorrelogram(seurat_obj)
dev.off()
#模块雷达图
p<-ModuleRadarPlot(
  seurat_obj,
  group.by = 'celltype',
  barcodes = rownames(seurat_obj@meta.data),
  axis.label.size=4,
  grid.label.size=4
)
ggsave(paste0(outfolder, "ModuleRadarPlot.pdf"), p, width = 12, height = 8)















