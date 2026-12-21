library(tradeSeq)
library(Seurat)
library(SingleCellExperiment)
library(ggplot2)
library(slingshot)
library(qs)
library(tidyverse)
library(BiocParallel)

outfolder <-"/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_12_tradeSeq/"
celltype <- "Prohemocyte_Plasma_seed1"
nknot <- 6
seed <- 1

sling <- qread("/histor/wangxh/tangguodong/singlecell/data/GS_combin.bak/R/R_11_slingshot/Prohemocyte_Plasma_sling.qs")
counts <- sling@assays@data$counts
top_genes <- head(order(rowVars(counts), decreasing = TRUE), 3000)
top_counts <- counts[top_genes, ]

# 1. 提取 Lineage 1 的伪时间
# 查看伪时间矩阵，提取第一列（即 Lineage 1）
pt_lineage1 <- slingPseudotime(sling)[, 1]

# 2. 找到真正属于 Lineage 1 的细胞（伪时间不为 NA 的细胞）
# 注意：不在该分支上的细胞，伪时间会是 NA
cells_lineage1 <- colnames(sling)[!is.na(pt_lineage1)]

# 3. 数据子集化
# 提取这部分细胞的原始表达矩阵
counts_sub <- top_counts[, cells_lineage1]

# 提取这部分细胞的伪时间（去掉 NA）
pt_sub <- pt_lineage1[!is.na(pt_lineage1)]

# 4. 构建单谱系的权重组（全为 1）
# 因为只有一条线，所有细胞 100% 属于这条线
cell_weights_sub <- matrix(1, nrow = length(cells_lineage1), ncol = 1)
rownames(cell_weights_sub) <- cells_lineage1
colnames(cell_weights_sub) <- "Lineage1"

# 5. 重新运行 fitGAM（注意：这次不用给 sds 对象，直接给伪时间和权重）
set.seed(seed)
sce <- fitGAM(
  counts = counts_sub,
  pseudotime = pt_sub,
  cellWeights = cell_weights_sub,
  nknots = 6,  # 用你之前评估好的 k 值
  parallel = TRUE,BPPARAM = MulticoreParam(workers = 8),  
  verbose = TRUE
)

assoRes <- associationTest(sce)

diff.genes <- subset(assoRes, pvalue < 0.05)
diff.genes <- subset(diff.genes, meanLogFC > 0.5)
diff.genes <- diff.genes %>% arrange(desc(waldStat))

write.table(diff.genes,file = paste0(outfolder,celltype,"_diff.genes.tsv"),,sep = "\t", row.names = TRUE, quote = FALSE)

qsave(sce,paste0(outfolder,celltype,"_tradeSeq.qs"))

#后补
startRes <- startVsEndTest(sce)
startRes <- startRes %>% arrange(desc(waldStat))
startRes <- subset(startRes, pvalue<0.05)
filtered_res <- startRes[abs(startRes$logFClineage1) > 0.5, ]
write.table(filtered_res,file = paste0(outfolder,celltype,"_startVsEndTest_diff.genes.tsv"),,sep = "\t", row.names = TRUE, quote = FALSE)

expr_mat <- assay(sce, "counts")
plotSmoothers(sce, expr_mat, gene = "LG08819")












