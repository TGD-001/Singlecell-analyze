library(tidyverse)
library(scRNAtoolVis)

outfolder <- "./R/R_07_DEG/"
infolder <- "./R/R_07_DEG/"

file_pattern <- "^(down|up)_.+?_28_14_degs\\.tsv$"
file_paths <- list.files(
  path = infolder,
  pattern = file_pattern,
  full.names = TRUE  # 返回完整路径
)
# 移除第10个元素
file_paths <- file_paths[-10]
#因为Plasma_GRP+14天细胞数太少所以用特定组别的差异基因
file_paths <- c (file_paths, "./R/R_07_DEG//down_Plasma_GRP+_28_21_degs.tsv", "./R/R_07_DEG//up_Plasma_GRP+_28_21_degs.tsv")

processed_dfs <- list()

# 遍历每个文件处理
for (curr_path in file_paths) {
  # 提取纯文件名（不含路径）
  curr_filename <- basename(curr_path)
  
  # 步骤1：提取关键信息（基于28_14固定段，精准提取）
  ## 提取调控方向（down/up）
  reg_dir <- str_extract(curr_filename, "^(down|up)")
  ## 提取细胞类型：删除前缀（down/up_）和后缀（_28_14_degs.tsv）
  cell_type <- curr_filename %>%
    str_remove(paste0("^", reg_dir, "_")) %>%  # 去掉开头的down_/up_
    str_remove("_28_14_degs\\.tsv$")           # 去掉结尾的_28_14_degs.tsv
  
  # 步骤2：读取并处理文件（新增列放右侧）
  df <- tryCatch({
    read.delim(curr_path, sep = "\t",row.names = 1) %>% 
      rownames_to_column("gene") %>%  # 行名转为列
      mutate(
        cluster = cell_type,        # 新增：细胞类型
      ) %>% 
      # 调整列顺序：新增列放在所有原有列的右侧
      relocate(`cluster`, `gene`, .after = last_col())
  }, error = function(e) {
    message(paste("⚠️ 处理文件失败：", curr_filename, "，错误：", e$message))
    return(NULL)
  })
  
  # 仅保留处理成功的数据
  if (!is.null(df)) {
    processed_dfs[[curr_filename]] <- df
    message(paste("✅ 已处理：", curr_filename, "（细胞类型：", cell_type, "，调控方向：", reg_dir, "）"))
  }
}

merged_df <- bind_rows(processed_dfs)

p <- jjVolcano(
  diffData = merged_df,
  topGeneN = 3,
  legend.position = c(0.92,0.92),
  tile.col = rainbow(14) 
)
p <- p +
  scale_y_continuous(
    limits = c(-15, 15),  # 自定义Y轴上下限
    breaks = seq(-15,15, by = 2)  # 自定义刻度（可选，让轴更整齐）
  )

ggsave(paste0(outfolder,"all_DEG_valcano.pdf"), p, width = 20, height = 12)

