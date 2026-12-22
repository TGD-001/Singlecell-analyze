library(SingleCellExperiment)
library(Seurat)
library(zellkonverter)

outfolder <-"seurat/"
species <- "mouse"

# 1. 标准读取h5ad
sce <- readH5AD('SKM_mouse_pp_cells2nuclei_2022-03-30.h5ad')

# 2. 提取稀疏表达矩阵
expr_mat <- assay(sce, "X")
cell_meta <- as.data.frame(colData(sce))

# 3. 初始化Seurat
srt <- CreateSeuratObject(counts = expr_mat, meta.data = cell_meta, project = "Mouse_SKM")

# 4. 手动导入UMAP、scVI降维（解决之前找不到X_umap的问题）
## UMAP
umap_emb <- reducedDim(sce, "X_umap")
colnames(umap_emb) <- c("UMAP_1", "UMAP_2")
srt[["umap"]] <- CreateDimReducObject(embeddings = umap_emb, key = "UMAP_", assay = "RNA")

p <- DimPlot(srt, group.by = "annotation", reduction = "umap")
ggsave(paste0(outfolder, "species","_umap.pdf"), p, width = 12, height = 8)

saveRDS(srt, file = paste0(outfolder, "species","_seurat.rds"))








