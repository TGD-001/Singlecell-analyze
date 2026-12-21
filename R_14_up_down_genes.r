#求脂肪细胞差异基因先升后降的基因，并按照总变化幅度排序
up21_14degs <- read.table("up_Adipocyte_21_14_degs.tsv")
down28_21degs <- read.table("down_Adipocyte_28_21_degs.tsv")

up21_14genes <- rownames(up21_14degs)
down28_21genes <- rownames(down28_21degs)

keygenes <- intersect(up21_14genes,down28_21genes)

up21_14degs_key <- up21_14degs[rownames(up21_14degs) %in% keygenes, ]
down28_21degs_key <- down28_21degs[rownames(down28_21degs) %in% keygenes, ]

up21_14degs_key_fc <- up21_14degs_key[, "avg_log2FC", drop = FALSE]
down28_21degs_key_fc <- down28_21degs_key[, "avg_log2FC", drop = FALSE]
down28_21degs_key_fc[, "avg_log2FC"] <- abs(down28_21degs_key_fc[, "avg_log2FC"])

colnames(up21_14degs_key_fc) <- "up21_14"
colnames(down28_21degs_key_fc) <- "down28_21"

up21_14degs_key_fc$gene <- rownames(up21_14degs_key_fc)
down28_21degs_key_fc$gene <- rownames(down28_21degs_key_fc)
merged_fc <- merge(up21_14degs_key_fc, down28_21degs_key_fc, by = "gene", all = TRUE)

merged_fc$sum_fc <- merged_fc$up21_14 + merged_fc$down28_21
merged_fc <- merged_fc[order(merged_fc$sum_fc, decreasing = TRUE), ]
write.table(merged_fc, paste0("Adipocyte_up_down_genes.tsv"),sep = "\t", row.names = FALSE, quote = FALSE)

































