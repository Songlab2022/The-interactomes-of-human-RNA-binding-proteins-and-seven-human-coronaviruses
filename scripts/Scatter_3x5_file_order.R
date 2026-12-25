# ==========================================================
# 散点图 - 3行5列（仅文件顺序），图例在第三行第二列
# Y轴0-8%，间隔2%，散点大小0.8
# ==========================================================

setwd("D:/work/2026/20260501APOBEC and C-to-U RNA editing/FGS/20260626xshell/20260809/results_AI_qual30_cov30/all_txt")

library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# ---------- 1. 读取数据 ----------
files <- list.files(pattern = "\\.all\\.levels\\.txt$", full.names = TRUE)
cat("找到", length(files), "个文件\n")

read_sample <- function(filepath) {
  sample_name <- gsub("\\.all\\.levels\\.txt$", "", basename(filepath))
  df <- tryCatch({
    read_delim(filepath, delim = "\t", col_types = cols(.default = col_character()))
  }, error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  colnames(df) <- tolower(gsub("^#", "", colnames(df)))
  df <- df %>% filter(!grepl("^#", !!sym(colnames(df)[1])))
  if (!all(c("chrom", "position", "editlevel") %in% colnames(df))) {
    warning(paste("跳过", basename(filepath), "：缺少必需列"))
    return(NULL)
  }
  df <- df %>%
    mutate(
      Pos = as.numeric(position),
      EditLevel = as.numeric(editlevel),
      SampleID = sample_name
    ) %>%
    filter(!is.na(EditLevel)) %>%
    select(SampleID, Chr = chrom, Pos, EditLevel)
  return(df)
}

all_data <- bind_rows(lapply(files, read_sample))
if (is.null(all_data) || nrow(all_data) == 0) stop("没有有效数据")
cat("总记录数:", nrow(all_data), "\n")

# ---------- 2. 解析样本信息 ----------
num_to_gene <- c(
  "1" = "AGO2", "2" = "METTL3", "3" = "QKI", "4" = "RBM10",
  "5" = "RPS11", "6" = "UNR", "7" = "PHF6", "8" = "CDC40",
  "9" = "SFPQ", "10" = "YTHDF1"
)
letter_to_gene <- c(
  "a" = "YTHDC1", "b" = "DDX24", "c" = "YBX3", "d" = "G3BP1",
  "e" = "STAU1", "f" = "NOP56", "g" = "HNRNPC", "h" = "TDP43",
  "i" = "ELAVL1", "j" = "IMP3"
)
letter_group <- c(
  "a" = "Medium", "b" = "Medium", "c" = "Medium", "d" = "Medium",
  "e" = "Weak", "f" = "Weak", "g" = "Weak", "h" = "Weak",
  "i" = "Weak", "j" = "None"
)

parse_sample <- function(sample_id) {
  parts <- strsplit(sample_id, "-")[[1]]
  last <- parts[length(parts)]
  if (last %in% c("A", "M", "O")) {
    condition <- last
    gene_id <- parts[length(parts)-1]
  } else {
    condition <- NA
    gene_id <- last
  }
  if (gene_id %in% names(num_to_gene)) {
    gene <- num_to_gene[gene_id]
    group <- "Strong"
  } else if (gene_id %in% names(letter_to_gene)) {
    gene <- letter_to_gene[gene_id]
    group <- letter_group[gene_id]
  } else {
    return(NULL)
  }
  if (is.na(condition)) {
    if (gene_id %in% names(num_to_gene)) {
      cond <- "RBP"
    } else {
      cond <- "ADAR"
    }
  } else {
    if (condition == "A")      cond <- "ADAR"
    else if (condition == "M") cond <- "ADAR_mt"
    else if (condition == "O") cond <- "RBP"
    else cond <- NA
  }
  return(data.frame(Gene = gene, Group = group, Condition = cond, stringsAsFactors = FALSE))
}

sample_parsed <- lapply(unique(all_data$SampleID), function(id) {
  res <- parse_sample(id)
  if (!is.null(res)) {
    res$SampleID <- id
  }
  return(res)
})
sample_parsed <- bind_rows(sample_parsed)

data_plot <- all_data %>%
  left_join(sample_parsed, by = "SampleID") %>%
  filter(!is.na(Gene))

# ---------- 3. 合并三个条件的数据 ----------
gene_conditions <- data_plot %>%
  select(Gene, Chr, Pos, Condition, EditLevel) %>%
  pivot_wider(names_from = Condition, values_from = EditLevel, values_fill = 0)

if (!"RBP" %in% colnames(gene_conditions)) gene_conditions$RBP <- 0
if (!"ADAR" %in% colnames(gene_conditions)) gene_conditions$ADAR <- 0
if (!"ADAR_mt" %in% colnames(gene_conditions)) gene_conditions$ADAR_mt <- 0

# 按 ADAR 编辑水平降序排序位点
gene_plots <- gene_conditions %>%
  group_by(Gene) %>%
  arrange(desc(ADAR)) %>%
  mutate(SiteIndex = row_number()) %>%
  ungroup()

# ---------- 4. 颜色定义与图例标签 ----------
cond_colors <- c(
  "RBP" = "#808080",
  "ADAR" = "#fdc086",
  "ADAR_mt" = "#80b1d3"
)
cond_labels <- c(
  "RBP" = "RBP",
  "ADAR" = "ADAR",
  "ADAR_mt" = "ADAR_mtation"
)

# ---------- 5. 绘图函数（可控制是否显示图例） ----------
plot_gene <- function(gene_df, gene_name, show_legend = FALSE) {
  if (nrow(gene_df) == 0) {
    return(ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3))
  }
  df_long <- gene_df %>%
    select(SiteIndex, RBP, ADAR, ADAR_mt) %>%
    pivot_longer(cols = c(RBP, ADAR, ADAR_mt), names_to = "Condition", values_to = "EditLevel")
  
  p <- ggplot(df_long, aes(x = SiteIndex, y = EditLevel, color = Condition)) +
    geom_point(size = 0.8, alpha = 0.7, shape = 19) +   # size 改为 0.8
    scale_color_manual(values = cond_colors, labels = cond_labels) +
    scale_y_continuous(
      limits = c(0, 0.08), 
      breaks = seq(0, 0.08, 0.02),
      labels = scales::percent,
      expand = c(0.01, 0)
    ) +
    labs(x = NULL, y = NULL, title = gene_name) +
    theme_classic() +
    theme(
      axis.text = element_text(size = 6),
      axis.title = element_blank(),
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
      axis.ticks = element_line(linewidth = 0.2),
      axis.ticks.length = unit(1, "mm"),
      plot.title = element_text(size = 8, hjust = 0.5),
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "mm"),
      aspect.ratio = 1
    )
  
  # 控制图例显示
  if (show_legend) {
    p <- p +
      theme(
        legend.position = c(0.85, 0.85),
        legend.justification = c(1, 1),
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 6),
        legend.key.size = unit(0.4, "cm"),
        legend.margin = margin(0,0,0,0)
      ) +
      guides(color = guide_legend(override.aes = list(size = 2)))
  } else {
    p <- p + theme(legend.position = "none")
  }
  return(p)
}

# ---------- 6. 定义文件顺序（删去 YBX3，用 IMP3 替代） ----------
file_genes <- c("UNR", "METTL3", "QKI", "YTHDF1", "SFPQ", 
                "IMP3", "G3BP1", "ELAVL1", "TDP43", "HNRNPC")

# ---------- 7. 生成所有基因的子图数据 ----------
gene_data_list <- list()
for (gene in unique(gene_plots$Gene)) {
  gene_data_list[[gene]] <- gene_plots %>% filter(Gene == gene)
}

# 生成文件顺序的子图
file_plots <- list()
for (gene in file_genes) {
  if (gene %in% names(gene_data_list)) {
    p <- plot_gene(gene_data_list[[gene]], gene, show_legend = FALSE)
  } else {
    p <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3)
  }
  file_plots[[gene]] <- p
}

# ---------- 8. 构建图例图（单独） ----------
legend_df <- data.frame(
  x = 1, y = 1,
  Condition = factor(c("RBP", "ADAR", "ADAR_mt"), levels = c("RBP", "ADAR", "ADAR_mt"))
)
legend_plot <- ggplot(legend_df, aes(x = x, y = y, color = Condition)) +
  geom_point(size = 2) +
  scale_color_manual(values = cond_colors, labels = cond_labels) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.justification = "center",
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.6, "cm")
  )

# ---------- 9. 构建3行5列布局 ----------
spacer <- plot_spacer()

# 第一行：文件顺序前5个
row1 <- c(file_plots[file_genes[1:5]], rep(list(spacer), 0))
# 第二行：文件顺序后5个
row2 <- c(file_plots[file_genes[6:10]], rep(list(spacer), 0))
# 第三行：图例（第二列）+ 4个空位
row3 <- c(list(spacer), list(legend_plot), rep(list(spacer), 3))

# 转换为patchwork对象
row1_plot <- wrap_plots(row1, ncol = 5)
row2_plot <- wrap_plots(row2, ncol = 5)
row3_plot <- wrap_plots(row3, ncol = 5)

# 垂直组合，高度相等
final_plot <- (row1_plot / row2_plot / row3_plot) +
  plot_layout(heights = c(1, 1, 0.8))  # 第三行稍矮一些，因为只有图例

# ---------- 10. 导出 PDF ----------
ggsave("Scatter_3x5_file_order.pdf", final_plot, width = 210, height = 297, units = "mm", device = cairo_pdf, limitsize = FALSE)
cat("散点图已保存：Scatter_3x5_file_order.pdf\n全部完成！\n")