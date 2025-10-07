#!/usr/bin/env Rscript 
suppressPackageStartupMessages({
  library(data.table); library(ape); library(ggplot2)
  library(ggtree); library(ggnewscale); library(readr); library(dplyr); library(tibble)
})
source("src/R/fig_bootstrap.R")  # 需有：DIR_PAPER_DATA(), DIR_R_FIG(), save_figure()/theme_paper()


stopx <- function(...) { message(sprintf(...)); quit(status=1) }

# ---------------- 参数 ----------------
# 用法：Rscript scripts/plotting/fig_pks_tree_rec.R [tree_file] [--per_tip_cm 0.45] [--label_lineheight 0.8]
args <- commandArgs(trailingOnly = TRUE)
tree_arg <- ifelse(length(args) >= 1 && !grepl("^--", args[1]), args[1], DIR_PAPER_DATA("pks_tree.tre"))

per_tip_idx <- which(args == "--per_tip_cm")
per_tip_cm  <- if (length(per_tip_idx) == 1 && length(args) >= per_tip_idx + 1) as.numeric(args[per_tip_idx+1]) else 0.35
if (is.na(per_tip_cm) || per_tip_cm <= 0) per_tip_cm <- 0.45

# NEW: 控制贴纸的行高，使高亮更“矮”
lh_idx <- which(args == "--label_lineheight")
label_lineheight <- if (length(lh_idx) == 1 && length(args) >= lh_idx + 1) as.numeric(args[lh_idx+1]) else 0.8
if (is.na(label_lineheight) || label_lineheight <= 0) label_lineheight <- 0.8

# <<< NEW flip 参数：连续翻转祖先节点（多个用 ; 或 , 分隔） >>>
flip_idx <- which(args == "--flip_at")
flip_at  <- if (length(flip_idx) == 1 && length(args) >= flip_idx + 1) args[flip_idx+1] else NA_character_

# 裸文件名或不存在时，到 paper_data 下找
resolve_in_paper_data <- function(p) {
  if (grepl("/", p)) {
    if (file.exists(p)) return(p)
    return(DIR_PAPER_DATA(basename(p)))
  } else {
    return(DIR_PAPER_DATA(p))
  }
}
tree_file <- resolve_in_paper_data(tree_arg)
if (!file.exists(tree_file)) stopx("树文件不存在: %s", tree_file)

# ---- 输出路径：SVG 到 R_figure；TSV 到 paper_data/rec_tree ----
base_name <- basename(tree_file)
base_name <- sub("\\.(treefile|contree)$", "", base_name, ignore.case = TRUE)
base_name <- sub("\\.tre$", "", base_name, ignore.case = TRUE)
base_name <- sub("\\.nwk$", "", base_name, ignore.case = TRUE)
ts <- format(Sys.time(), "%Y%m%d_%H%M%S")

out_svg_dir   <- DIR_R_FIG()
out_data_dir  <- DIR_PAPER_DATA("rec_tree")
dir.create(out_svg_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_data_dir, recursive = TRUE, showWarnings = FALSE)

out_svg        <- file.path(out_svg_dir,  sprintf("%s_%s.svg", base_name, ts))
tip_order_file <- file.path(out_data_dir, sprintf("%s_%s_tip_order.tsv", base_name, ts))

# ---------------- 数据读取 ----------------
read_tree_safely <- function(f) {
  base <- basename(f)
  if (grepl("\\.(treefile|contree)$", base, ignore.case = TRUE)) {
    tr <- treeio::read.iqtree(f)
  } else {
    tr_phy <- ape::read.tree(f)
    tr <- treeio::as.treedata(tr_phy)
  }
  if (!is.null(tr@phylo)) tr@phylo <- ape::unroot(tr@phylo)
  tr
}
tree <- read_tree_safely(tree_file)

# <<< NEW flip 工具 & 在 phylo 上先行翻转 >>>
children_of <- function(tr_phylo, node) tr_phylo$edge[tr_phylo$edge[,1] == as.integer(node), 2]
parse_nodes <- function(x){
  if (is.na(x)) return(integer(0))
  xs <- unlist(strsplit(x, "[;,]+"))
  xs <- suppressWarnings(as.integer(xs))
  xs[!is.na(xs)]
}
flip_tree_ancestors <- function(tr_phylo, flips){
  nodes <- parse_nodes(flips)
  done <- c()
  for (nd in nodes){
    kids <- children_of(tr_phylo, nd)
    if (length(kids) != 2) {
      message(sprintf("⚠ 节点 %d 的子节点数=%d，需=2 才能翻转；跳过。", nd, length(kids)))
      next
    }
    before <- kids
    tr_phylo <- ape::rotate(tr_phylo, nd)
    after  <- children_of(tr_phylo, nd)
    message(sprintf("before flip@%d kids: %s | after: %s",
                    nd, paste(before, collapse=","), paste(after, collapse=",")))
    done <- c(done, nd)
  }
  if (length(done)) message("✔ flipped at nodes: ", paste(done, collapse = ","))
  tr_phylo
}
if (!is.null(tree@phylo) && !is.na(flip_at)) {
  tree@phylo <- flip_tree_ancestors(tree@phylo, flip_at)
  # <<< 关键：重建 treedata，防止旧 treedata 缓存覆盖旋转后的 phylo >>>
  tree <- treeio::as.treedata(tree@phylo)
}

read_table2 <- function(f, cols) {
  df <- suppressMessages(readr::read_tsv(f, col_names = FALSE, show_col_types = FALSE, progress = FALSE))
  if (ncol(df) < length(cols)) stop(sprintf("列数不足: %s", f))
  names(df)[seq_along(cols)] <- cols
  df
}
id2genus_file        <- DIR_PAPER_DATA("proteinID2genus.txt")
protein2species_file <- DIR_PAPER_DATA("proteinID2species.txt")
genus_map_file       <- DIR_PAPER_DATA("genus_map.txt")
for (f in c(id2genus_file, protein2species_file, genus_map_file)) {
  if (!file.exists(f)) stopx("映射文件不存在: %s", f)
}
id2genus_df <- read_table2(id2genus_file,        c("ID","Genus")) %>% as_tibble()
species_df  <- read_table2(protein2species_file, c("Protein_ID","Species")) %>% as_tibble()
genus_map_df<- read_table2(genus_map_file,       c("Genus","Lifestyle","Clade","Order","Suborder")) %>% as_tibble()

# 去重以避免 many-to-many
genus_map_df <- genus_map_df %>%
  group_by(Genus) %>%
  summarise(
    Lifestyle = dplyr::first(na.omit(Lifestyle)),
    Clade     = dplyr::first(na.omit(Clade)),
    Order     = dplyr::first(na.omit(Order)),
    Suborder  = dplyr::first(na.omit(Suborder)),
    .groups = "drop"
  )

# 标签整合
tip_label_df <- tibble(OriginalID = tree@phylo$tip.label) %>%
  mutate(Protein_ID = OriginalID, JoinKey = OriginalID) %>%
  left_join(species_df,   by="Protein_ID") %>%
  left_join(id2genus_df,  by=c("OriginalID"="ID")) %>%
  left_join(genus_map_df, by="Genus") %>%
  mutate(DisplayName = coalesce(Species, Genus, OriginalID)) %>%
  distinct(JoinKey, .keep_all = TRUE)

# 配色
lifestyle_colors <- c(
  "Animal-parasitic"="#E64B35","Free-living"="#4DBBD5","Plant-parasitic"="#00A087",
  "Entomopathogenic"="#F39C12","Free-living/Entomopathogenic"="#AB47BC"
)
suborder_colors <- c(
  "Rhabditina"     = "#D32F2F",
  "Spirurina"      = "#1976D2",
  "Tylenchina"     = "#388E3C",
  "Monhysterina"   = "#FBC02D",
  "Plectina"       = "#db6516ff",
  "Desmodorina"    = "#7B1FA2",
  "Enoplida"       = "#5D4037",
  "Mermithida"     = "#F57C00",
  "Dorylaimida"    = "#00796B",
  "Linhomoeina"    = "#455A64",
  "Trichinellida"  = "#C2185B",
  "Axonolaimoidea" = "#0097A7",
  "Chromadoroidea" = "#AFB42B",
  "Dioctophymatida"= "#6A1B9A",
  "Mononchida"     = "#8D6E63",
  "Triplonchida"   = "#0288D1"
)

ensure_factor <- function(x, lv) { y <- as.character(x); y[is.na(y) | !y %in% lv] <- "Others"; factor(y, levels=c(lv,"Others")) }
tip_label_df <- tip_label_df %>%
  mutate(Suborder = ensure_factor(Suborder, names(suborder_colors)),
         Lifestyle= ensure_factor(Lifestyle, names(lifestyle_colors)))

# 作图
g0 <- ggtree(tree, layout = "rectangular") %<+% tip_label_df

# <<< 在图对象上按祖先节点做可视化翻转（用其两个直接孩子成对 flip） >>>
if (!is.na(flip_at)) {
  nodes <- parse_nodes(flip_at)
  for (nd in nodes) {
    kids <- if (!is.null(tree@phylo)) children_of(tree@phylo, nd) else integer(0)
    if (length(kids)==2) {
      g0 <- ggtree::flip(g0, kids[1], kids[2])
    } else {
      message(sprintf("⚠ plot-flip 跳过节点 %d（孩子数=%d）", nd, length(kids)))
    }
  }
}

xmax <- max(g0$data$x, na.rm = TRUE)
p <- g0 +
  geom_tiplab(
    aes(label = DisplayName, fill = Suborder),
    geom = "label",
    size = 2.5, align = TRUE,
    label.padding = unit(0.10,"lines"),
    label.r = unit(0.08,"lines"),
    label.size = NA, color = "black", alpha = 0.5,
    offset = 0.1, linetype = "dotted", line.color = "grey80", line.size = 0.1,
    lineheight = label_lineheight
  ) +
  scale_fill_manual(
    name = "Suborder",
    values = c(suborder_colors, "Others"="grey90"),
    guide = guide_legend(order=1, override.aes=list(size=6, shape=22, color="black"),
                         keywidth=unit(0.6,"cm"), keyheight=unit(0.6,"cm"))
  ) +
  ggnewscale::new_scale_fill() +
  geom_point(
    data = function(df) df[df$isTip,],
    aes(x = x, y = y, fill = Lifestyle),
    shape = 21, size = 3.2, color = "black", stroke = 0.2
  ) +
  scale_fill_manual(
    name = "Lifestyle",
    values = c(lifestyle_colors, "Others"="grey70"),
    guide = guide_legend(order=2, override.aes=list(shape=21, color="black", size=4))
  ) +
  coord_cartesian(xlim = c(0, xmax + 7))

# 主题（去网格/外框/坐标轴/刻度）
p <- p +
  tryCatch(
    if (exists("theme_paper")) {
      tryCatch(theme_paper(8), error = function(e) theme_paper())
    } else {
      theme_minimal(base_size = 8)
    },
    error = function(e) theme_minimal(base_size = 8)
  ) +
  theme(
    legend.position = "right", legend.box = "vertical",
    panel.grid = element_blank(),
    axis.line = element_blank(), axis.ticks = element_blank(),
    axis.text = element_blank(), axis.title = element_blank(),
    panel.border = element_blank()
  )

# 高度 = 每 tip 固定间距 × tip 数量（可用 --per_tip_cm 覆盖）
n_tips <- length(tree@phylo$tip.label)
width_cm  <- 18
height_cm <- max(8, n_tips * per_tip_cm)

# ---------------- 保存（统一走 fig_bootstrap.R 的 save_fig） ----------------
if (!exists("save_fig")) stop("save_fig() 未在 src/R/fig_bootstrap.R 中定义。")

# 用 fig_bootstrap 的命名规则（含时间戳）
name2 <- tryCatch(.build_name(base_name), error = function(e) base_name)

# 让 save_fig 生成图（格式/时间戳/目录都由 fig_bootstrap 决定，通常到 DIR_R_FIG()）
save_fig(
  p, name = base_name,
  width = width_cm, height = height_cm, units = "cm",
  dpi = 300
)

# TSV 放到 paper_data/rec_tree，文件名前缀与图一致（含时间戳）
tip_order_file <- file.path(DIR_PAPER_DATA("rec_tree"), sprintf("%s_tip_order.tsv", name2))

p$data %>% filter(isTip) %>% arrange(desc(y)) %>%
  mutate(Base_ID = sub("(_[AKC][0-9]+_\\d+-\\d+.*)$", "", label)) %>%
  select(Base_ID, label, y) %>% write_tsv(tip_order_file)

# 回显：尽量给出已知路径；有啥格式就报啥（存在才打印）
svg_path <- tryCatch(fig_path(name2, "svg"), error = function(e) NA_character_)
pdf_path <- tryCatch(fig_path(name2, "pdf"), error = function(e) NA_character_)

cat(sprintf("Tips: %d  | per_tip_cm: %.3f  | height_cm: %.2f\n", n_tips, per_tip_cm, height_cm))
cat(sprintf("Label lineheight: %.2f\n", label_lineheight))
if (!is.na(svg_path) && file.exists(svg_path)) cat(sprintf("✅ SVG: %s\n", svg_path))
if (!is.na(pdf_path) && file.exists(pdf_path)) cat(sprintf("✅ PDF: %s\n", pdf_path))
cat(sprintf("✅ TSV: %s\n", tip_order_file))
flush.console()
