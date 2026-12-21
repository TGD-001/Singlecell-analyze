library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyverse)

#所有细胞差异基因条形堆叠图

outfolder <- "./R/R_07_DEG/"
infolder <- "./R/R_07_DEG/"
seurat_obj <- readRDS("./R/R_02_Integration/integration_annotation.rds")
unique_celltypes <- unique(seurat_obj$celltype)

# 初始化空数据框，用于存储所有结果
result_all <- data.frame(
  cell = character(),
  up_early = integer(),
  up_only21_steady = integer(),
  up_only21_nosteady = integer(),
  up_later = integer(),
  down_early = integer(),
  down_only21_steady = integer(),
  down_only21_nosteady = integer(),
  down_later = integer(),
  stringsAsFactors = FALSE
)

for (celltype in unique_celltypes) {
  # 定义读取文件并提取行名的函数（自动处理文件不存在的情况）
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
  
  up_21_14_file <- paste0(infolder, "up_", celltype, "_21_14_degs.tsv")
  up_28_14_file <- paste0(infolder, "up_", celltype, "_28_14_degs.tsv")
  down_28_21_file <- paste0(infolder, "down_", celltype, "_28_21_degs.tsv")

  down_21_14_file <- paste0(infolder, "down_", celltype, "_21_14_degs.tsv")
  down_28_14_file <- paste0(infolder, "down_", celltype, "_28_14_degs.tsv")
  up_28_21_file <- paste0(infolder, "up_", celltype, "_28_21_degs.tsv")

  up_21_14_degs <- read_degs_rownames(up_21_14_file)
  up_28_14_degs <- read_degs_rownames(up_28_14_file)
  down_28_21_degs <- read_degs_rownames(down_28_21_file)
  
  down_21_14_degs <- read_degs_rownames(down_21_14_file)
  down_28_14_degs <- read_degs_rownames(down_28_14_file)
  up_28_21_degs <- read_degs_rownames(up_28_21_file)  
  
  up_only21_steady_pro = length(setdiff(setdiff(up_21_14_degs,up_28_14_degs), down_28_21_degs))
  down_only21_steady_pro = length(setdiff(setdiff(down_21_14_degs,down_28_14_degs),up_28_21_degs))

  deg_result <- data.frame(
  cell = celltype,
  up_early = length(intersect(up_21_14_degs,up_28_14_degs)),
  up_only21_steady = length(setdiff(setdiff(up_21_14_degs,up_28_14_degs), down_28_21_degs)),
  up_only21_nosteady = length(setdiff(setdiff(up_21_14_degs,up_28_14_degs), up_only21_steady_pro)), 
  up_later = length(setdiff(up_28_14_degs,up_21_14_degs)),
  down_early = length(intersect(down_21_14_degs,down_28_14_degs)),
  down_only21_steady = length(setdiff(setdiff(down_21_14_degs,down_28_14_degs),up_28_21_degs)),
  down_only21_nosteady = length(setdiff(setdiff(down_21_14_degs,down_28_14_degs),down_only21_steady_pro)),
  down_later = length(setdiff(down_28_14_degs,down_21_14_degs)), 
  stringsAsFactors = FALSE
  )
  result_all <- rbind(result_all,deg_result)
}

write.table(result_all, paste0(outfolder,"all_deg_result.tsv"),sep = "\t", row.names = FALSE, quote = FALSE)

df_long <- result_all %>%
  pivot_longer(
    cols = -cell,
    names_to = "deg_type",
    values_to = "count"
  ) %>%
  mutate(
    direction = ifelse(grepl("up", deg_type), "up", "down"),
    # 下调类的count转负值
    count = ifelse(direction == "down", -count, count)
  )%>%
  mutate(deg_type = factor(deg_type, levels = c("down_early", "down_only21_steady","down_only21_nosteady", "down_later", "up_early", "up_only21_steady","up_only21_nosteady", "up_later")))

deg_colors <- c(
  # up组：浅红→中红→深红（低饱和度，更沉稳）
  "up_early" = "#F8C0C0",   # 浅红（带灰调，柔和不刺眼）
  "up_only21_steady" = "#E66464",  # 中红（饱和度适中，区分度高）
  "up_only21_nosteady" = "#C42E2E",   # 深红（CNS常用的稳重红色）
  "up_later" = "#991A1A",
  # down组：浅蓝→中蓝→深蓝（低饱和度，质感更高级）
  "down_early" = "#C0D8F0", # 浅蓝（带灰调，柔和）
  "down_only21_steady" = "#6495E6",# 中蓝（Nature常用的专业蓝色）
  "down_only21_nosteady" = "#2E5AC4",  # 深蓝（稳重且不突兀）
  "down_later" = "#1A4A99"
)

p <- ggplot(df_long, aes(x = count, y = reorder(cell, count), fill = deg_type)) +
  # 横向堆叠柱状图
  geom_col(width = 0.8) +
  # 配色
  scale_fill_manual(values = deg_colors, 
                    name = "DEG Type") +
  # 坐标轴调整：负值区域显示为正数
  scale_x_continuous(
    breaks = seq(-4000, 4000, 1000),
    labels = abs(seq(-4000, 4000, 1000)),
    limits = c(-4000, 4000)
  ) +
  # 标题和标签
  labs(
    title = "DEG Count by Cell Type (Up vs Down)",
    x = "DEG Count",
    y = "Cell Type"
  ) +
  # 主题美化
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),
    legend.position = "top"
  )
ggsave(paste0(outfolder,"all_DEG.pdf"), p, width = 12, height = 8)
