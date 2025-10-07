#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2)
  library(stringr); library(tibble)
})
# 需要：DIR_PAPER_DATA(), DIR_R_FIG(), save_fig(), fig_path(), .build_name()
source("src/R/fig_bootstrap.R")

stopx <- function(...) { cat(sprintf(...), "\n"); quit(status = 1) }

# ================== CLI 参数 ==================
# 用法：
#   Rscript scripts/plotting/fig_nterpro_domains_for_rec_tree.R \
#     <interpro.tsv> [tree_tip_order.tsv] \
#     [--base NAME] [--per_tip_cm 0.35] \
#     [--label protein|protein_base|species|genus] \
#     [--label_map ProteinID2Label.tsv] \
#     [--y_mode even|tree]   # 默认 even：强制等高
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stopx("缺少 interpro.tsv。示例：Rscript scripts/plotting/fig_nterpro_domains_for_rec_tree.R ./paper/paper_data/pks.interpro.tsv ./paper/R_figure/pks_tip_order.tsv --base pks_domains --per_tip_cm 0.35 --label protein --y_mode even")

# 位置参数
ip_tsv_arg    <- args[1]
tip_order_arg <- if (length(args) >= 2 && !grepl("^--", args[2])) args[2] else NA_character_

# 取数字/字符串参数
get_num_arg <- function(flag, default) {
  i <- which(args == flag)
  v <- if (length(i)==1 && length(args)>=i+1) suppressWarnings(as.numeric(args[i+1])) else NA_real_
  if (is.na(v) || v <= 0) default else v
}
get_str_arg <- function(flag, default = NA_character_) {
  i <- which(args == flag)
  if (length(i)==1 && length(args)>=i+1) args[i+1] else default
}

per_tip_cm     <- get_num_arg("--per_tip_cm", 0.35)
base_name_flag <- get_str_arg("--base", NA_character_)
label_mode     <- tolower(get_str_arg("--label", "genus"))
label_map_flag <- get_str_arg("--label_map", NA_character_)
y_mode         <- tolower(get_str_arg("--y_mode", "even"))  # 关键：默认等高

# ============== 解析路径（允许只给文件名，默认到 paper_data 下找） ==============
resolve_in_paper_data <- function(p) {
  if (is.na(p) || !nzchar(p)) return(NA_character_)
  if (grepl("/", p)) { if (file.exists(p)) return(p); return(DIR_PAPER_DATA(basename(p))) }
  DIR_PAPER_DATA(p)
}
interpro_file  <- resolve_in_paper_data(ip_tsv_arg)
if (!file.exists(interpro_file)) stopx("interpro.tsv 不存在: %s", interpro_file)

tree_order_file <- resolve_in_paper_data(tip_order_arg)
if (!is.na(tree_order_file) && !file.exists(tree_order_file)) {
  cat(sprintf("⚠️  未找到 tree_tip_order 文件（忽略对齐）：%s\n", tree_order_file))
  tree_order_file <- NA_character_
}

# base_name：--base 优先，否则从 interpro 文件名推导
base_from_ip <- {
  bn <- basename(interpro_file)
  bn <- sub("\\.tsv(\\.gz)?$", "", bn, ignore.case = TRUE)
  bn <- sub("\\.interpro(scan)?$", "", bn, ignore.case = TRUE)
  bn
}
base_name <- if (!is.na(base_name_flag) && nzchar(base_name_flag)) base_name_flag else base_from_ip
base_name <- gsub("[/\\\\]+", "_", base_name)

# ================== 依赖映射（paper_data 下） ==================
RES_DIR <- "/wormg/20250829-nemamide_project/resources"
mapping_file     <- file.path(RES_DIR, "domain_mapping.csv")
species_map_file <- file.path(RES_DIR, "proteinID2species.txt")
genus_map_file   <- file.path(RES_DIR, "proteinID2genus.txt")
for (f in c(mapping_file, species_map_file, genus_map_file))
  if (!file.exists(f)) stopx("映射/配置文件不存在: %s", f)

# 可选：自定义标签映射（两列：Protein_ID \t Label）
custom_label_map <- NULL
if (!is.na(label_map_flag) && nzchar(label_map_flag)) {
  label_map_path <- resolve_in_paper_data(label_map_flag)
  if (!file.exists(label_map_path)) stopx("--label_map 文件不存在: %s", label_map_path)
  cm <- suppressMessages(readr::read_tsv(label_map_path, show_col_types = FALSE))
  if (ncol(cm) < 2) stopx("--label_map 至少需要两列：Protein_ID 和 Label")
  if (!"Protein_ID" %in% names(cm)) names(cm)[1] <- "Protein_ID"
  if (!"Label"      %in% names(cm)) names(cm)[2] <- "Label"
  custom_label_map <- cm %>% select(Protein_ID, Label) %>% mutate(Label = as.character(Label))
}

# ================== tree tip 顺序（可选） ==================
tip_order_df <- NULL
if (!is.na(tree_order_file)) {
  tip_order_df <- suppressMessages(readr::read_tsv(tree_order_file, show_col_types = FALSE)) %>%
    mutate(Base_ID = sub("(_[AKC][0-9]+_\\d+-\\d+.*)$", "", label))
}

# ================== 读取映射 ==================
domain_map  <- suppressMessages(readr::read_csv(mapping_file, show_col_types = FALSE))
species_map <- suppressMessages(readr::read_tsv(species_map_file, col_names = c("Protein_ID","Species"), show_col_types = FALSE))
genus_map   <- suppressMessages(readr::read_tsv(genus_map_file,   col_names = c("Protein_ID","Genus"),   show_col_types = FALSE))

# ================== 读取 InterProScan TSV ==================
column_names <- c(
  "Protein_ID","Hash","Length","Database_Type","Database_ID",
  "Domain_Description","Start","End","Score","Is_Hypothetical",
  "Date","InterPro_ID","Functional_Description"
)
data <- suppressMessages(readr::read_tsv(interpro_file, col_names = column_names, show_col_types = FALSE, comment = ""))

# 规范字段 & 映射 Domain_Group
data <- data %>%
  mutate(
    Database_ID = trimws(Database_ID),
    InterPro_ID = trimws(InterPro_ID),
    InterPro_ID = ifelse(is.na(InterPro_ID) | InterPro_ID == "", "-", InterPro_ID)
  ) %>%
  left_join(domain_map, by = c("Database_ID","InterPro_ID"))

# 自动补齐缺失映射
missing <- data %>% filter(is.na(Domain_Group)) %>% distinct(Database_ID, InterPro_ID)
if (nrow(missing) > 0) {
  cat("⚠️  以下组合缺少 Domain_Group，已追加到 domain_mapping.csv（组别留空，后续可手工补充）：\n")
  print(missing)
  domain_map <- bind_rows(domain_map, mutate(missing, Domain_Group = "")) %>% distinct()
  suppressMessages(readr::write_csv(domain_map, mapping_file))
  data <- data %>% select(-Domain_Group) %>% left_join(domain_map, by = c("Database_ID","InterPro_ID"))
}

# ================== Domain 层级与配色 ==================
domain_levels <- c("KS","AT","A","DH","C","KR","ACP/PCP","TE",
                   "Aminotransferase","SDR","ER","ECH","TR","Unclassified")
domain_colors <- c(
  "KS"="#E41A1C","AT"="#377EB8","A"="#4DAF4A","DH"="#984EA3",
  "C"="#FF7F00","KR"="#FFFF90","ACP/PCP"="grey70","TE"="#F781BF",
  "Aminotransferase"="#a2c2d6","ER"="#66C2A5","ECH"="#AAED12",
  "TR"="#8DA0CB","SDR"="#FDC086","Unclassified"="white"
)
data <- data %>%
  mutate(
    Domain_Group = ifelse(is.na(Domain_Group) | Domain_Group == "", "Unclassified", Domain_Group),
    Domain_Group = factor(Domain_Group, levels = domain_levels)
  )

# ================== 蛋白基本信息 & 标签选择 ==================
length_data <- data %>%
  select(Protein_ID, Length) %>% distinct() %>%
  left_join(species_map, by = "Protein_ID") %>%
  left_join(genus_map,   by = "Protein_ID") %>%
  mutate(
    Species_Label = ifelse(is.na(Species), "Unknown", Species),
    Genus_Label   = ifelse(is.na(Genus),   "Unknown", Genus),
    Base_ID       = sub("(_[AKC][0-9]+_\\d+-\\d+.*)$", "", Protein_ID)
  )

# 自定义标签优先
if (!is.null(custom_label_map)) {
  length_data <- length_data %>% left_join(custom_label_map, by = "Protein_ID")
}

# 决定 Label
label_mode <- match.arg(label_mode, choices = c("protein","protein_base","species","genus"))
length_data <- length_data %>%
  mutate(
    Label_auto = dplyr::case_when(
      label_mode == "protein"      ~ Protein_ID,
      label_mode == "protein_base" ~ Base_ID,
      label_mode == "species"      ~ Species_Label,
      label_mode == "genus"        ~ Genus_Label,
      TRUE                         ~ Species_Label
    ),
    Label = if (!is.null(custom_label_map)) coalesce(Label, Label_auto) else Label_auto
  )

# ================== 与 tree 对齐 & 等高控制 ==================
if (!is.null(tip_order_df)) {
  # 保留树的顺序，但强制等间距 y（默认）
  length_data <- length_data %>%
    left_join(tip_order_df %>% select(Base_ID, y), by = "Base_ID") %>%
    filter(!is.na(y)) %>%
    arrange(y)

  if (y_mode == "even") {
    # 关键：按顺序重编号 y = n..1，确保每行等高
    n_rows <- nrow(length_data)
    length_data$y <- rev(seq_len(n_rows))
  } else {
    # 保留 tree 的原始连续坐标（可能不等距）
    # 为了更稳，仍按 y 排序
    length_data <- length_data %>% arrange(y)
  }
} else {
  # 无树文件：按 Genus + Protein_ID（或你也可以改成按 Label）
  length_data <- length_data %>%
    arrange(Genus_Label, Protein_ID) %>%
    mutate(y = rev(seq_len(n())))
}

# ================== 对齐锚点（优先 AT，其次 C） ==================
align_at <- data %>% filter(Domain_Group == "AT", !is.na(Start)) %>%
  mutate(Start = as.numeric(Start), Length = as.numeric(Length)) %>%
  filter(Start >= Length * 0.5) %>%  # 只用 3' 半段的 AT 作为对齐点
  group_by(Protein_ID) %>% summarise(AT_Align = max(Start), .groups = "drop")

align_c <- data %>% filter(Domain_Group == "C", !is.na(Start)) %>%
  mutate(Start = as.numeric(Start)) %>%
  group_by(Protein_ID) %>% summarise(C_Align = min(Start), .groups = "drop")

align_all <- length_data %>%
  left_join(align_at, by = "Protein_ID") %>%
  left_join(align_c,  by = "Protein_ID") %>%
  mutate(Align_Pos = coalesce(AT_Align, C_Align, 0)) %>%
  select(Protein_ID, Align_Pos, y, Label, Length) %>%
  rename(Protein_Length = Length)

# 合并坐标
data <- data %>%
  left_join(align_all, by = "Protein_ID") %>%
  mutate(
    Start_aligned  = as.numeric(Start)  - Align_Pos,
    End_aligned    = as.numeric(End)    - Align_Pos,
    Length_aligned = as.numeric(Protein_Length) - Align_Pos
  )

# ================== 画布尺寸（等高控制） ==================
n_tips    <- length(unique(align_all$y))
height_cm <- max(8, n_tips * per_tip_cm)

# 宽度估计
max_label_chars  <- max(nchar(as.character(align_all$Label)), na.rm = TRUE)
label_width_cm   <- max_label_chars * 0.12
protein_width_cm <- max(align_all$Protein_Length, na.rm = TRUE) / 1000
legend_width_cm  <- 4.0
width_cm         <- label_width_cm + protein_width_cm + legend_width_cm

# ================== 绘图 ==================
p <- ggplot() +
  geom_segment(
    data = align_all,
    aes(x = 0 - Align_Pos, xend = Protein_Length - Align_Pos, y = y, yend = y),
    color = "black", linewidth = 0.4
  ) +
  geom_rect(
    data = data,
    aes(xmin = Start_aligned, xmax = End_aligned, ymin = y - 0.36, ymax = y + 0.36, fill = Domain_Group),
    color = "black", linewidth = 0.2
  ) +
  scale_y_continuous(
    breaks = align_all$y,
    labels = align_all$Label,
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = domain_colors, drop = FALSE,
    guide = guide_legend(
      title = "Domain Group",
      keywidth  = grid::unit(0.4, "cm"),
      keyheight = grid::unit(0.4, "cm"),
      ncol = 1
    )
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    legend.key.size = grid::unit(0.4, "cm"),
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_blank(),
    plot.margin = margin(2, 6, 2, 6, "pt")
  )

# ================== 保存 ==================
if (!exists("save_fig")) stop("save_fig() 未在 src/R/fig_bootstrap.R 中定义。")
save_fig(p, name = base_name, width = width_cm, height = height_cm, units = "cm", dpi = 300)

name2 <- tryCatch(.build_name(base_name), error = function(e) base_name)

out_data_dir <- DIR_PAPER_DATA("rec_tree")
if (!dir.exists(out_data_dir)) dir.create(out_data_dir, recursive = TRUE, showWarnings = FALSE)
rects_tsv <- file.path(out_data_dir, sprintf("%s_domains_rects.tsv", name2))
suppressMessages(write_tsv(
  data %>% select(Protein_ID, Domain_Group, Start_aligned, End_aligned, y),
  rects_tsv
))

svg_path <- tryCatch(fig_path(name2, "svg"), error = function(e) NA_character_)
pdf_path <- tryCatch(fig_path(name2, "pdf"), error = function(e) NA_character_)
cat(sprintf("Rows(matched = tips): %d  | per_tip_cm: %.3f  | height_cm: %.2f | y_mode: %s\n",
            n_tips, per_tip_cm, height_cm, y_mode))
cat(sprintf("Width(cm): label %.2f + protein %.2f + legend %.2f = %.2f\n",
            label_width_cm, protein_width_cm, legend_width_cm, width_cm))
if (!is.na(svg_path) && file.exists(svg_path)) cat(sprintf("✅ SVG: %s\n", svg_path))
if (!is.na(pdf_path) && file.exists(pdf_path)) cat(sprintf("✅ PDF: %s\n", pdf_path))
cat(sprintf("✅ Rects TSV: %s\n", rects_tsv))
flush.console()
