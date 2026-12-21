library(tidyverse)  # 批量处理+数据框操作
library(VennDiagram) # 画韦恩图
library(UpSetR)      # 提取交集内容（韦恩图超过5组时更清晰）
library(RColorBrewer)


#Plasma_GRP+差异基因都用28/21差异基因
outfolder <- "./R/R_08_upset/"

# 1. 获取所有上调基因的文件路径
up_files <- list.files("./R/R_07_DEG/", pattern = "^up_.*_28_14_degs.tsv", full.names = TRUE)

# 2. 批量读取文件，每个细胞类型的上调基因存为列表（名称=细胞类型）
up_genes_list <- up_files %>%
  set_names(str_extract(., "(?<=up_).*(?=_28_14_degs.tsv)")) %>% # 提取细胞类型作为列表名
  map(~ read.table(., sep = "\t", header = TRUE, row.names = 1) %>% rownames()) # 读文件并提取基因名

# 3、列表转换为矩阵形式
up_gene_matrix <- up_genes_list %>%
  # 将列表转为“细胞类型-基因”的数据框
  enframe(name = "celltype", value = "gene") %>%
  unnest(cols = gene) %>%
  # 标记基因在该细胞类型中是否存在（1=存在）
  mutate(present = 1) %>%
  # 宽格式转换（基因→行，细胞类型→列）
  pivot_wider(
    names_from = celltype, 
    values_from = present, 
    values_fill = 0  # 不存在的基因填0
  ) %>%
  # 将基因名设为行名
  column_to_rownames(var = "gene")

# 将行名转为第1列，列名设为gene
up_gene_matrix_with_gene <- up_gene_matrix %>% rownames_to_column(var = "gene")
write.table(up_gene_matrix_with_gene, file = paste0(outfolder, "up_G28_G14_intersections.tsv"), sep = "\t",row.names = FALSE, quote = FALSE)

if(false){
# 绘制UpSet图（支持任意数量的细胞类型）
n_celltypes <- ncol(up_gene_matrix)
bar_colors <- c(brewer.pal(min(12, n_celltypes), "Set3"), brewer.pal(min(12, n_celltypes), "Paired"))[1:n_celltypes]

pdf(paste0(outfolder, "UpSet_freq_G28_G14.pdf"), width = 20, height = 15)
p <- upset(
  up_gene_matrix,  # 存在矩阵
  order.by = "freq",  # 按交集大小排序（从大到小）
  nset = ncol(up_gene_matrix),  # 显示所有细胞类型（默认只显示5个，需手动指定）
  nintersects = 70,  #保留基因集数目
  mainbar.y.label = "Intersection Size",  # 主柱状图Y轴标签（交集基因数）
  sets.x.label = "Gene Count per Cell Type",  # 集合柱状图X轴标签（每个细胞类型的基因数）
  text.scale = 1.8,  # 字体放大（避免拥挤）
  point.size = 3,  # 点的大小
  line.size = 1.5,  # 连线的粗细
  main.bar.color = 'blue', # 柱状图颜色  
  sets.bar.color= bar_colors, # 条形图条形的颜色
  mb.ratio = c(0.6, 0.4),  # 主图与集合柱状图的比例
)
print(p)
dev.off()

pdf(paste0(outfolder, "UpSet_degree_G28_G14.pdf"), width = 20, height = 15)
p <- upset(
  up_gene_matrix,  # 存在矩阵
  order.by = "degree",  # 按交集大小排序（从大到小）
  nset = ncol(up_gene_matrix),  # 显示所有细胞类型（默认只显示5个，需手动指定）
  nintersects = 70,  #保留基因集数目
  mainbar.y.label = "Intersection Size",  # 主柱状图Y轴标签（交集基因数）
  sets.x.label = "Gene Count per Cell Type",  # 集合柱状图X轴标签（每个细胞类型的基因数）
  text.scale = 1.8,  # 字体放大（避免拥挤）
  point.size = 3,  # 点的大小
  line.size = 1.5,  # 连线的粗细
  main.bar.color = 'blue', # 柱状图颜色
  sets.bar.color= bar_colors, # 条形图条形的颜色
  mb.ratio = c(0.6, 0.4),  # 主图与集合柱状图的比例
)
print(p)
dev.off()
 }
