# ==========================================================
# 自定义布局散点图（AGO2, UNR, QKI, IMP3）
# 6行4列，每行高度相等，图例动态显示实际条件
# ==========================================================

setwd("D:/work/2026/20260501APOBEC and C-to-U RNA editing/FGS/20260626xshell/20260825/all_txt")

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
    read_delim(filepath, delim = "\t", col_names = FALSE, comment = "#", 
               col_types = cols(.default = col_character()))
  }, error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) return(NULL)
  if (ncol(df) < 6) {
    warning(paste("跳过", basename(filepath), "：列数不足"))
    return(NULL)
  }
  df <- df %>%
    mutate(
      Chr = as.character(X1),
      Pos = as.numeric(X2),
      EditLevel = as.numeric(X6),
      SampleID = sample_name
    ) %>%
    filter(!is.na(EditLevel)) %>%
    select(SampleID, Chr, Pos, EditLevel)
  return(df)
}

all_data <- bind_rows(lapply(files, read_sample))
if (is.null(all_data) || nrow(all_data) == 0) stop("没有有效数据")
cat("总记录数:", nrow(all_data), "\n")

# ---------- 2. 解析文件名（支持 IMP3 的 -Jo 为 RBP） ----------
parse_sample <- function(sample_id) {
  parts <- strsplit(sample_id, "-")[[1]]
  if (grepl("AGO2-PCDH", sample_id, fixed = TRUE)) {
    return(data.frame(Gene = "AGO2", Condition = "PCDH", stringsAsFactors = FALSE))
  }
  last <- parts[length(parts)]
  if (grepl("AGO2", last, fixed = TRUE) && last == "AGO2") {
    return(data.frame(Gene = "AGO2", Condition = "RBP", stringsAsFactors = FALSE))
  }
  gene <- parts[length(parts)-1]
  cond_str <- last
  if (gene %in% c("UNR", "QKI", "IMP3")) {
    if (gene %in% c("UNR", "QKI")) {
      if (cond_str == "6A" || cond_str == "3A") {
        cond <- "ADAR"
      } else if (cond_str == "6M" || cond_str == "3M") {
        cond <- "ADAR_mt"
      } else if (cond_str == "6" || cond_str == "3") {
        cond <- "RBP"
      } else {
        cond <- NA
      }
    } else if (gene == "IMP3") {
      if (cond_str == "J") {
        cond <- "ADAR"
      } else if (cond_str == "JM") {
        cond <- "ADAR_mt"
      } else if (cond_str == "Jo") {
        cond <- "RBP"
      } else {
        cond <- NA
      }
    }
  } else {
    gene <- NA
    cond <- NA
  }
  if (is.na(gene) || is.na(cond)) {
    warning(paste("无法解析样本:", sample_id))
    return(NULL)
  }
  return(data.frame(Gene = gene, Condition = cond, stringsAsFactors = FALSE))
}

sample_info <- lapply(unique(all_data$SampleID), function(id) {
  res <- parse_sample(id)
  if (!is.null(res)) {
    res$SampleID <- id
  }
  return(res)
})
sample_info <- bind_rows(sample_info)

data_plot <- all_data %>%
  inner_join(sample_info, by = "SampleID") %>%
  filter(!is.na(Gene))

cat("各基因条件记录数:\n")
print(table(data_plot$Gene, data_plot$Condition))

# ---------- 3. 构建每个基因的宽格式数据 ----------
gene_plots_list <- list()
for (g in unique(data_plot$Gene)) {
  df_gene <- data_plot %>% filter(Gene == g)
  actual_conds <- unique(df_gene$Condition)
  wide <- df_gene %>%
    select(Chr, Pos, Condition, EditLevel) %>%
    pivot_wider(names_from = Condition, values_from = EditLevel, values_fill = 0)
  # 确定排序列：AGO2 按 PCDH，其他按 ADAR（若无则按第一个）
  if (g == "AGO2" && "PCDH" %in% colnames(wide)) {
    sort_col <- "PCDH"
  } else if ("ADAR" %in% colnames(wide)) {
    sort_col <- "ADAR"
  } else {
    sort_col <- actual_conds[1]
  }
  wide <- wide %>%
    arrange(desc(!!sym(sort_col))) %>%
    mutate(SiteIndex = row_number()) %>%
    select(SiteIndex, all_of(actual_conds))
  gene_plots_list[[g]] <- list(data = wide, conds = actual_conds)
}

# ---------- 4. 颜色定义 ----------
cond_colors <- c(
  "RBP" = "#808080",
  "ADAR" = "#fdc086",
  "ADAR_mt" = "#80b1d3",
  "PCDH" = "#800080"
)

# ---------- 5. 绘图函数（带图例，修正 scale_color_manual） ----------
plot_gene <- function(gene_data, gene_name, conds, y_label = FALSE) {
  if (nrow(gene_data) == 0) {
    return(ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3))
  }
  df_long <- gene_data %>%
    pivot_longer(cols = all_of(conds), names_to = "Condition", values_to = "EditLevel")
  
  p <- ggplot(df_long, aes(x = SiteIndex, y = EditLevel, color = Condition)) +
    geom_point(size = 0.8, alpha = 0.7, shape = 19) +
    scale_color_manual(
      values = cond_colors,
      breaks = conds          # 只显示实际存在的条件，标签自动使用条件名
    ) +
    scale_y_continuous(
      limits = c(0, 0.08), 
      breaks = seq(0, 0.08, 0.02),
      labels = c("0", "2", "4", "6", "8"),
      expand = c(0.01, 0)
    ) +
    labs(x = NULL, y = if (y_label) "Editing level (%)" else NULL, title = gene_name) +
    theme_classic() +
    theme(
      axis.text = element_text(size = 6),
      axis.title = element_text(size = 7),
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.2),
      axis.ticks = element_line(linewidth = 0.2),
      axis.ticks.length = unit(1, "mm"),
      plot.title = element_text(size = 8, hjust = 0.5),
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "mm"),
      legend.position = c(0.85, 0.85),
      legend.justification = c(1, 1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = 6),
      legend.key.size = unit(0.4, "cm"),
      legend.margin = margin(0,0,0,0),
      aspect.ratio = 1
    ) +
    guides(color = guide_legend(override.aes = list(size = 1.5)))
  return(p)
}

# ---------- 6. 生成四个子图 ----------
plots <- list()
# AGO2（第一行第一列）
gene <- "AGO2"
if (gene %in% names(gene_plots_list)) {
  info <- gene_plots_list[[gene]]
  plots[["AGO2"]] <- plot_gene(info$data, gene, info$conds, y_label = TRUE)
} else {
  plots[["AGO2"]] <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3)
}
# UNR（第二行第一列）
gene <- "UNR"
if (gene %in% names(gene_plots_list)) {
  info <- gene_plots_list[[gene]]
  plots[["UNR"]] <- plot_gene(info$data, gene, info$conds, y_label = FALSE)
} else {
  plots[["UNR"]] <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3)
}
# QKI（第二行第二列）
gene <- "QKI"
if (gene %in% names(gene_plots_list)) {
  info <- gene_plots_list[[gene]]
  plots[["QKI"]] <- plot_gene(info$data, gene, info$conds, y_label = FALSE)
} else {
  plots[["QKI"]] <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3)
}
# IMP3（第三行第一列）
gene <- "IMP3"
if (gene %in% names(gene_plots_list)) {
  info <- gene_plots_list[[gene]]
  plots[["IMP3"]] <- plot_gene(info$data, gene, info$conds, y_label = FALSE)
} else {
  plots[["IMP3"]] <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No data", size=3)
}

# ---------- 7. 构建6行4列布局（每行高度相等） ----------
spacer <- plot_spacer()

row1 <- wrap_plots(c(list(plots[["AGO2"]]), rep(list(spacer), 3)), ncol = 4)
row2 <- wrap_plots(c(list(plots[["UNR"]]), list(plots[["QKI"]]), rep(list(spacer), 2)), ncol = 4)
row3 <- wrap_plots(c(list(plots[["IMP3"]]), rep(list(spacer), 3)), ncol = 4)
row4 <- wrap_plots(rep(list(spacer), 4), ncol = 4)
row5 <- wrap_plots(rep(list(spacer), 4), ncol = 4)
row6 <- wrap_plots(rep(list(spacer), 4), ncol = 4)

# 合并为6行，每行高度相等（均为1）
final_plot <- wrap_plots(row1, row2, row3, row4, row5, row6, ncol = 1, heights = rep(1, 6))

# ---------- 8. 输出纵向A4 PDF ----------
ggsave("Scatter_custom_layout_equal_height-new0.8.pdf", final_plot, width = 210, height = 297, units = "mm", device = cairo_pdf, limitsize = FALSE)
cat("散点图已保存：Scatter_custom_layout_equal_height.pdf\n全部完成！\n")