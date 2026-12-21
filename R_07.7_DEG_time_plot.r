library(tidyverse)
#画各细胞类型21/14，28/14的差异基因数量，上调下调分别在轴上下
# 只读取21_14、28_14文件，过滤28_21
file_list <- list.files(pattern = "(21_14|28_14)_degs.tsv$")

deg_count <- map_dfr(file_list, function(f){
  # 1. 提取 up / down
  direction <- str_extract(f, "^(up|down)")
  
  # 核心正则：捕获 up_ / down_ 之后，到 _数字 之前所有字符
  celltype <- str_extract(f, "(?<=^(up|down)_).*?(?=_[0-9])")
  
  # 提取时间分组
  time_comp <- str_extract(f, "21_14|28_14")
  
  # 读取基因数
  df <- read_tsv(f)
  gene_num <- nrow(df)
  
  tibble(
    celltype = celltype,
    time_group = time_comp,
    direction = direction,
    gene_count = gene_num
  )
})

# 设定因子顺序
deg_count$time_group <- factor(deg_count$time_group, levels = c("21_14","28_14"))
cell_fixed_order <- c("Adipocyte","Myocyte","Myocyte_Act88F+","MTJ","NMJ","Tracheal","Glial","Prohemocyte","oenocytoids","oenocytoids_COMP+","Plasma","Plasma_Ten-m+")
deg_count$celltype <- factor(deg_count$celltype, levels = cell_fixed_order)

# 上下对称数值
deg_sym <- deg_count %>% mutate(value = ifelse(direction == "up", gene_count, -gene_count))

ggplot(deg_sym, aes(x = celltype, y = value, fill = time_group)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.8) +
  geom_hline(yintercept = 0, linewidth = 0.6, color = "black") +
  scale_fill_manual(
    values = c("21_14"="#4E79A7","28_14"="#E15759","28_21"="#59A14F"),
    labels = c("21d vs14d","28d vs14d","28d vs21d"),
    name = "Age comparison"
  ) +
  labs(x = "Cell type", y = "Number of DEGs (Up positive / Down negative)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))

ggsave("sym_deg_bar_regex.png", width = 22, height = 9, dpi = 300)

