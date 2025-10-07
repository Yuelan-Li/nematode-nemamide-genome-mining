#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggtree); library(treeio); library(ape); library(dplyr)
  library(ggplot2); library(ggnewscale); library(readr); library(ggtreeExtra)
})

# ===== 统一配置 =====
if (file.exists("src/R/fig_bootstrap.R")) {
  source("src/R/fig_bootstrap.R")
}

# ===== CLI 参数 =====
# 1) 必填：树文件 (*.treefile / *.nwk / *.contree)
# 2) 可选：输出标签（OUT_TAG，用于图/表命名），默认 "Fig_KS_tree"
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript fig_ks_tree.R <tree_file> [OUT_TAG]", call. = FALSE)
}
IN_TREE <- args[1]
OUT_TAG <- if (length(args) >= 2) args[2] else "Fig_KS_tree"

# ===== 路径助手（若未定义则回退） =====
.dir_paper_data <- function(tag) {
  if (exists("DIR_PAPER_DATA", mode = "function")) {
    return(DIR_PAPER_DATA(tag))
  } else {
    d <- file.path("paper", "paper_data", tag)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    return(d)
  }
}
.save_fig <- function(tag, plot, width_cm = 20, height_cm = 20, bg = "white") {
  if (exists("save_fig", mode = "function")) {
    # 你的一体化导出，要求 units="cm"
    save_fig(tag, plot, w = width_cm, h = height_cm, units = "cm", bg = bg)
  } else {
    # 回退：保存到 paper/R_figure/<tag>.{svg,pdf}
    fig_dir <- file.path("paper", "R_figure")
    dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
    svg_path <- file.path(fig_dir, paste0(tag, ".svg"))
    pdf_path <- file.path(fig_dir, paste0(tag, ".pdf"))
    ggsave(svg_path, plot = plot, width = width_cm, height = height_cm, units = "cm", dpi = 300, bg = bg)
    ggsave(pdf_path, plot = plot, width = width_cm, height = height_cm, units = "cm", dpi = 300, bg = bg)
    message("Saved: ", svg_path)
    message("Saved: ", pdf_path)
  }
}

# ===== 输入文件（全部写死到 DIR_PAPER_DATA） =====
# 你可以在同一目录下放：
#   proteinID2genus.txt
#   genus_map.txt
#   KS_module_status.txt
id2genus_file <- DIR_PAPER_DATA("proteinID2genus.txt")
genus_map_file <- DIR_PAPER_DATA("genus_map.txt")
ks_status_file <- DIR_PAPER_DATA("KS_module_status.txt")

# 若用户环境未提供 DIR_PAPER_DATA()，上述三行会报错；
# 这里提供兜底：当不存在时，退回到 paper/paper_data/OUT_TAG 下查找
if (!exists("DIR_PAPER_DATA", mode = "function")) {
  warn_once <- function(msg) message("[WARN] ", msg)
  warn_once("DIR_PAPER_DATA() not found. Falling back to paper/paper_data/<OUT_TAG>/.")
  fallback_dir <- .dir_paper_data(OUT_TAG)
  tryCatch({
    # 若文件不存在则尝试回退
    if (!file.exists(id2genus_file)) id2genus_file <- file.path(fallback_dir, "proteinID2genus.txt")
    if (!file.exists(genus_map_file)) genus_map_file <- file.path(fallback_dir, "genus_map.txt")
    if (!file.exists(ks_status_file)) ks_status_file <- file.path(fallback_dir, "KS_module_status.txt")
  }, error = function(e) {})
}

# ===== 读入数据 =====
tree <- read.iqtree(IN_TREE)
tree@phylo <- unroot(tree@phylo)

id2genus_df <- read.table(id2genus_file, sep = "\t", header = FALSE,
                          col.names = c("OriginalID","Genus"), quote = "", comment.char = "")
genus_map_df <- read.table(genus_map_file, sep = "\t", header = FALSE,
                           col.names = c("Genus","Lifestyle","Clade","Order","Suborder"),
                           quote = "", comment.char = "")
ks_status_df <- read.table(ks_status_file, sep = "\t", header = FALSE,
                           col.names = c("OriginalID","KS_Status"), quote = "", comment.char = "")

tip_df <- tibble(OriginalID = tree@phylo$tip.label) %>%
  left_join(id2genus_df, by = "OriginalID") %>%
  left_join(genus_map_df, by = "Genus") %>%
  left_join(ks_status_df, by = "OriginalID") %>%
  mutate(
    KS_Status = factor(KS_Status,
      levels = c("KS1+KS2+KS3","KS2+KS3","KS3","Incomplete")),
    Lifestyle = factor(Lifestyle,
      levels = c("Animal-parasitic","Entomopathogenic","Free-living",
                 "Free-living/Entomopathogenic","Plant-parasitic"))
  ) %>%
  distinct(OriginalID, .keep_all = TRUE)

# ===== 配色（保持原逻辑） =====
colors_ls <- c(
  "Animal-parasitic"="#E64B35","Free-living"="#4DBBD5","Plant-parasitic"="#00A087",
  "Entomopathogenic"="#F39C12","Free-living/Entomopathogenic"="#AB47BC"
)
colors_ks <- c(
  "KS1+KS2+KS3" = "#FF9800",
  "KS3"         = "#607D8B",
  "Incomplete"  = "#BDBDBD"
)
colors_sub <- c(
  "Rhabditina"     = "#D32F2F",
  "Spirurina"      = "#1976D2",
  "Tylenchina"     = "#388E3C",
  "Plectina"       = "#db6516ff"
)

# ===== 作图（功能不变） =====
p <- ggtree(tree, layout = "fan") %<+% tip_df +
  # 最外圈: Lifestyle
  ggtreeExtra::geom_fruit(
    geom = geom_tile, mapping = aes(y = OriginalID, x = 2, fill = Lifestyle),
    width = 1, pwidth = 0.12, offset = 0.6, alpha = 0.7,
    color = "black", linewidth = 0.1
  ) +
  scale_fill_manual(name = "Lifestyle", values = colors_ls, guide = guide_legend(order = 3)) +

  new_scale_fill() +
  # 中环: Suborder
  ggtreeExtra::geom_fruit(
    geom = geom_tile, mapping = aes(y = OriginalID, x = 1, fill = Suborder),
    width = 1, pwidth = 0.12, offset = -0.4, alpha = 0.7,
    color = "black", linewidth = 0.1
  ) +
  scale_fill_manual(name = "Suborder", values = colors_sub, guide = guide_legend(order = 2)) +

  new_scale_fill() +
  # 最内圈点: KS_Status
  geom_tippoint(aes(fill = KS_Status), shape = 21, size = 2, color = "black") +
  scale_fill_manual(name = "KS Status", values = colors_ks, guide = guide_legend(order = 1)) +
  theme(legend.position = "right")

if (exists("theme_paper", mode = "function")) {
  p <- p + theme_paper()
}

# ===== 导出：图与 tip 顺序表 =====
.save_fig(OUT_TAG, p, width_cm = 20, height_cm = 20, bg = "white")

ts <- format(Sys.time(), "%Y%m%d-%H%M")
tip_tsv <- file.path(.dir_paper_data(OUT_TAG),
                     paste0(basename(IN_TREE), ts, "_tip_order.tsv"))
write.table(
  tip_df %>% select(OriginalID, Genus, KS_Status, Lifestyle, Suborder),
  file = tip_tsv, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE
)
cat("✅ Tip order written to:", tip_tsv, "\n")
