library(scTenifoldKnk)
library(Seurat)
library(dplyr)
library(ggplot2)
library(VennDiagram)

infolder <- "./R/R_07_DEG/"
outfolder <-"./R/R_11_scTenifoldKnk/"
kogene <- "LG02923"
cell <- "Myocyte"
group <- "G28"

seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
seurat_obj$celltype.age <- paste(seurat_obj$celltype,seurat_obj$group,sep = "_")
seurat_obj <- subset(seurat_obj, subset = celltype.age %in% c(paste0(cell,"_",group)))
#var_genes <- VariableFeatures(seurat_obj)
countmatrix <- GetAssayData(seurat_obj, slot = "counts")
#expr_matrix <- countmatrix[var_genes,]

set.seed(12345)
result <- scTenifoldKnk(countMatrix = countmatrix, 
                        gKO = kogene, #需要敲除的基因
                        qc = TRUE,#是否进行QC
                        qc_mtThreshold = 0.1,#mt阈值
                        qc_minLSize = 500,#文库阈值(细胞测到的基因总数)
                        nc_nNet = 10, #子网络数量
                        nc_nCells = min(500, ncol(countmatrix)), #每个网络中随机抽取的细胞数
                        nc_nComp = 3 #PCA 的主成分数量
                        )

print(str(result))

diff_reg <- result$diffRegulation
write.table(x = diff_reg, file = paste0(outfolder, cell, "_", group, "_", kogene,"_results.tsv"), sep = "\t", row.names = FALSE,quote = FALSE)

significant_genes <- result$diffRegulation[order(-result$diffRegulation$FC), ]
if (nrow(significant_genes) > 1) {
  significant_genes <- significant_genes[-1,]
  significant_genes <- significant_genes$gene[significant_genes$p.adj < 0.05]
  write.table(significant_genes, paste0(outfolder,cell, "_", group, "_", kogene,"_significant_genes.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE)
}else {
  message("注意：significant_genes 行数不足，无需删除第一行")
}

top_genes <- head(result$diffRegulation[order(-result$diffRegulation$FC), ], 21)
top_genes = top_genes[-1,]

p <- ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='steelblue') +
  coord_flip() +
  labs(title="Top 20 Differentially Regulated Genes",
       x="Gene", y="FC") +
  theme_minimal()

ggsave(paste0(outfolder,cell, "_", group, "_", kogene, "top20.pdf"), p, width = 12, height = 8)

read_degs_rownames <- function(file_path) {
  if (file.exists(file_path)) {
    # 文件存在：读取并提取行名
    degs <- read.delim(file_path, sep = "\t", row.names = 1, check.names = FALSE)
    #degs <- degs[abs(degs$avg_log2FC) > 0.5, ]
    return(rownames(degs))
    } else {
    # 文件不存在：返回空向量
    message(paste("警告：文件不存在", file_path))
    return(character(0))  # 空字符向量
   }
  }

up_28_14_file <- paste0(infolder, "up_", cell, "_28_14_degs.tsv")
down_28_14_file <- paste0(infolder, "down_", cell, "_28_14_degs.tsv")

up_28_14_degs <- read_degs_rownames(up_28_14_file)
down_28_14_degs <- read_degs_rownames(down_28_14_file)

venn.diagram(
  x = list(
    "up_degs" = up_28_14_degs, 
    "down_degs" = down_28_14_degs, 
    "KO_genes" = significant_genes
  ),
  filename = paste0(outfolder,cell,"_", group, "_", kogene,"_venn.png"),
  fill = c("lightblue", "lightgreen", "pink"),
  alpha = 0.5,
  cex = 2,
  cat.cex = 1.5,
  scaled = TRUE,
  cat.pos = c(0, 180, 90),
  cat.dist = c(0.05, 0.05, 0.05),
  margin = 0.1
)






