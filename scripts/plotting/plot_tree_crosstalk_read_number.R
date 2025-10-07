#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggtree)
  library(ape)
  library(ggnewscale)
  library(ggtreeExtra)
  library(RColorBrewer)
  library(scales)
})

# ===== 可选：统一配置 =====
if (file.exists("src/R/fig_bootstrap.R")) {
  source("src/R/fig_bootstrap.R")
}

# ===== 工具函数 =====
kv <- function(argv, key, default = NULL) {
  hit <- grep(paste0("^--", key, "="), argv, value = TRUE)
  if (length(hit) > 0) return(sub(paste0("^--", key, "="), "", hit[1]))
  return(default)
}
assert_file <- function(p, msg) if (!file.exists(p)) stop(msg, ": ", p)

.sanitize_tag <- function(tag, max_n = 120) {
  t <- gsub("[^A-Za-z0-9._-]+", "_", tag)
  if (nchar(t) > max_n) substr(t, 1, max_n) else t
}

.save_fig <- function(tag, plot, width_cm = 30, height_cm = 30, bg = "white") {
  tag <- .sanitize_tag(tag)
  ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
  tag_use <- paste0(tag, "_", ts)
  if (exists("save_fig", mode = "function")) {
    fml <- tryCatch(names(formals(save_fig)), error = function(e) character())
    args <- list()
    args[[1]] <- tag_use; args[[2]] <- plot
    names(args)[1:2] <- c(ifelse("tag" %in% fml, "tag", ""),
                          ifelse("plot" %in% fml, "plot", ""))
    if ("w" %in% fml)       args$w       <- width_cm
    if ("h" %in% fml)       args$h       <- height_cm
    if ("width" %in% fml)   args$width   <- width_cm
    if ("height" %in% fml)  args$height  <- height_cm
    if ("units" %in% fml)   args$units   <- "cm"
    if ("dpi" %in% fml)     args$dpi     <- 300
    if ("bg" %in% fml)      args$bg      <- bg
    ok <- tryCatch({ do.call(save_fig, args); TRUE }, error = function(e) {
      message("⚠ save_fig() failed: ", conditionMessage(e)); FALSE
    })
    if (ok) return(invisible(NULL))
    message("↳ Falling back to local ggsave (paper/R_figure)")
  }
  local_try <- function(dir_base, tag_use2) {
    dir.create(dir_base, recursive = TRUE, showWarnings = FALSE)
    svg_path <- file.path(dir_base, paste0(tag_use2, ".svg"))
    pdf_path <- file.path(dir_base, paste0(tag_use2, ".pdf"))
    ggsave(svg_path, plot = plot, width = width_cm, height = height_cm,
           units = "cm", dpi = 300, bg = bg)
    ggsave(pdf_path, plot = plot, width = width_cm, height = height_cm,
           units = "cm", dpi = 300, bg = bg)
    message("Saved: ", svg_path); message("Saved: ", pdf_path)
    TRUE
  }
  ok2 <- tryCatch(local_try(file.path("paper", "R_figure"), tag_use),
                  error = function(e) { message("⚠ ggsave fallback failed: ", conditionMessage(e)); FALSE })
  if (ok2) return(invisible(NULL))
  tag2 <- .sanitize_tag(tag_use, max_n = 80)
  message("↳ Final fallback to current dir with shorter name: ", tag2)
  tryCatch(local_try(".", tag2),
           error = function(e) stop("save failed even in cwd: ", conditionMessage(e)))
}

.make_pal <- function(levels_vec, brewer_name = "Set2") {
  n <- length(levels_vec)
  max_brewer <- brewer.pal.info[brewer_name, "maxcolors"]
  if (n <= max_brewer) cols <- brewer.pal(max(n, 3), brewer_name)[seq_len(n)] else cols <- hue_pal()(n)
  names(cols) <- levels_vec; cols
}
nn <- function(x){ x <- as.character(x); x[!is.na(x) & nzchar(x)] }
push_lowconf_last <- function(v){ if (length(v)==0) return(v); idx <- grepl("^low-confidence$", v, ignore.case=TRUE); c(v[!idx], v[idx]) }
mk_breaks <- function(levels_vec, desired_order=NULL){
  lv <- levels_vec
  if (!is.null(desired_order)) lv <- c(desired_order[desired_order %in% lv], lv[!lv %in% desired_order])
  lv <- push_lowconf_last(lv); unique(lv[!is.na(lv) & nzchar(lv)])
}

# ===== 参数解析 =====
argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) >= 5 && !grepl("^--", argv[1])) {
  nrps_meta_file <- argv[1]; pks_meta_file <- argv[2]; nrps_tree_file <- argv[3]; pks_tree_file <- argv[4]; OUT_TAG <- argv[5]
} else {
  nrps_meta_file <- kv(argv, "nrps_meta", NA)
  pks_meta_file  <- kv(argv, "pks_meta",  NA)
  nrps_tree_file <- kv(argv, "nrps_tree", NA)
  pks_tree_file  <- kv(argv, "pks_tree",  NA)
  OUT_TAG        <- kv(argv, "out_tag",   "Fig_PKS_NRPS_fan")
  if (any(is.na(c(nrps_meta_file, pks_meta_file, nrps_tree_file, pks_tree_file))))
    stop("Usage: Rscript plot_tree_crosstalk.R <nrps_meta.tsv> <pks_meta.tsv> <nrps_tree.nwk> <pks_tree.nwk> <out_tag>")
}
BG          <- kv(argv, "bg", "white")
W_CM        <- as.numeric(kv(argv, "w", "30"))
H_CM        <- as.numeric(kv(argv, "h", "30"))
ALPHA_TIP   <- as.numeric(kv(argv, "alpha_tip",  "1"))
ALPHA_TILE  <- as.numeric(kv(argv, "alpha_tile", "0.7"))
PT_PKS      <- as.numeric(kv(argv, "pt_pks", "2.2"))
PT_NRP      <- as.numeric(kv(argv, "pt_nrps","2.6"))
LW_TR       <- as.numeric(kv(argv, "lw_tree","0.3"))

# <<< 新增：节点开关 >>>
SHOW_NODES  <- as.logical(as.numeric(kv(argv, "show_nodes", "0")))

# 开口角模式
MODE        <- tolower(kv(argv, "mode", "per_tip"))
OPEN_ANG    <- as.numeric(kv(argv, "open_angle", "0"))
DEG_PER     <- kv(argv, "deg_per_tip", NA); DEG_PER <- if (is.na(DEG_PER)) NA_real_ else as.numeric(DEG_PER)
MATCH_REF   <- tolower(kv(argv, "match_density", "nrps"))

# KS palette
KS_PAL      <- kv(argv, "ks_palette", "fixed")

# —— 仅压缩 PKS 分支长度 —— 
BR_PKS      <- kv(argv, "branch_scale_pks", "1")

# 列名
COL_ORI <- "OriginalID"; COL_GEN <- "Genus"
COL_NRP <- "Pattern_Status"; COL_PKS <- "KS_Status"
COL_LS  <- "Lifestyle";      COL_SUB <- "Suborder"

# ===== 断言 & 读数据 =====
assert_file(nrps_meta_file, "NRPS meta file not found")
assert_file(pks_meta_file,  "PKS  meta file not found")
assert_file(nrps_tree_file, "NRPS tree file not found")
assert_file(pks_tree_file,  "PKS  tree file not found")

read_meta <- function(fp) read.table(fp, sep="\t", header=TRUE, check.names=FALSE, quote="", comment.char="")
nrps_raw <- read_meta(nrps_meta_file)
pks_raw  <- read_meta(pks_meta_file)

nrps_df <- nrps_raw %>% transmute(OriginalID, Genus, Pattern_Status, Lifestyle, Suborder) %>% mutate(across(everything(), as.character))
pks_df  <- pks_raw  %>% transmute(OriginalID, Genus, KS_Status,      Lifestyle, Suborder) %>% mutate(across(everything(), as.character))

# 属级交叉
nrps_genus <- nrps_df %>% select(Genus, Pattern_Status) %>% distinct()
pks_genus  <- pks_df %>% select(Genus, KS_Status)     %>% distinct()
pks_df  <- pks_df  %>% left_join(nrps_genus, by="Genus")
nrps_df <- nrps_df %>% left_join(pks_genus,  by="Genus")

combo <- bind_rows(
  pks_df  %>% select(OriginalID, Pattern_Status, KS_Status),
  nrps_df %>% select(OriginalID, Pattern_Status, KS_Status)
)

# ===== levels =====
# ----- 固定 NRPS 顺序 -----
pat_order <- c("NRPS-1b","NRPS-2b","NRPS-2a","NRPS-1a","NRPS-2c","Low-confidence")
lvl_pat <- nrps_df$Pattern_Status %>% unique() %>% nn() %>% mk_breaks(desired_order = pat_order)

lvl_ks_raw <- pks_df$KS_Status %>% unique() %>% nn()
ks_order   <- c("PKS-a","PKS-b","PKS-c","PKS-d")
lvl_ks     <- mk_breaks(lvl_ks_raw, desired_order = ks_order)

lvl_ls  <- union(nrps_df$Lifestyle %>% unique() %>% nn(), pks_df$Lifestyle %>% unique() %>% nn()) %>% push_lowconf_last()
lvl_sub <- union(nrps_df$Suborder  %>% unique() %>% nn(), pks_df$Suborder  %>% unique() %>% nn()) %>% push_lowconf_last()

nrps_df$Pattern_Status <- factor(nrps_df$Pattern_Status, levels=lvl_pat)
pks_df$KS_Status       <- factor(pks_df$KS_Status,       levels=lvl_ks)
nrps_df$Lifestyle <- factor(nrps_df$Lifestyle, levels=lvl_ls)
pks_df$Lifestyle  <- factor(pks_df$Lifestyle,  levels=lvl_ls)
nrps_df$Suborder  <- factor(nrps_df$Suborder,  levels=lvl_sub)
pks_df$Suborder   <- factor(pks_df$Suborder,   levels=lvl_sub)

# ===== 颜色 =====
if (tolower(KS_PAL) == "fixed") {
  colors_ks_fixed <- c(
    "PKS-a" = "#ff7f0e",
    "PKS-b" = "#17becf",
    "PKS-c" = "#bcbd22",
    "PKS-d" = "#8c564b"
  )
  colors_ks <- colors_ks_fixed[intersect(names(colors_ks_fixed), lvl_ks)]
  missing_ks <- setdiff(lvl_ks, names(colors_ks))
  if (length(missing_ks)>0) colors_ks <- c(colors_ks, setNames(rep("#bdbdbd", length(missing_ks)), missing_ks))
} else {
  pal_name <- match.arg(KS_PAL, c("Set1","Paired","Accent"))
  colors_ks <- if (length(lvl_ks)>0) .make_pal(lvl_ks, pal_name) else c()
}

colors_ls_fixed <- c(
  "Animal-parasitic"              = "#fdb462",
  "Free-living"                   = "#80ced6",
  "Plant-parasitic"               = "#b3de69",
  "Entomopathogenic"              = "#ffdf80",
  "Free-living/Entomopathogenic"  = "#cab2d6"
)
missing_ls <- setdiff(lvl_ls, names(colors_ls_fixed))
colors_ls  <- if (length(missing_ls) > 0) c(colors_ls_fixed, .make_pal(missing_ls, "Pastel1")) else colors_ls_fixed
colors_sub <- c("Plectina"="#db6516ff","Rhabditina"="#D32F2F","Spirurina"="#1976D2","Tylenchina"="#388E3C")

# ----- 固定 NRPS 颜色 -----
colors_pat_fixed <- c(
  "NRPS-1b"        = "#d62728", # red
  "NRPS-2b"        = "#1f77b4", # blue
  "NRPS-2a"        = "#2ca02c", # green
  "NRPS-1a"        = "#9467bd", # purple
  "NRPS-2c"        = "#ff7f0e", # orange
  "Low-confidence" = "#BDBDBD"  # gray
)
colors_pat <- colors_pat_fixed[intersect(names(colors_pat_fixed), lvl_pat)]

.force_gray <- function(v){ if(length(v)==0) return(v); nm <- names(v); if(is.null(nm)) return(v); idx <- tolower(nm)=="low-confidence"; if(any(idx)) v[idx] <- "#BDBDBD"; v }
colors_ks  <- .force_gray(colors_ks)
colors_ls  <- .force_gray(colors_ls)
colors_sub <- .force_gray(colors_sub)

# ===== breaks =====
br_pat <- mk_breaks(levels(nrps_df$Pattern_Status), desired_order = pat_order)
br_ks  <- mk_breaks(levels(pks_df$KS_Status), desired_order = ks_order)
br_ls  <- mk_breaks(levels(nrps_df$Lifestyle))
br_sub <- mk_breaks(levels(nrps_df$Suborder))

# ===== 树 =====
nrps_tree <- read.tree(nrps_tree_file)
pks_tree  <- read.tree(pks_tree_file)

# —— 分支压缩函数 —— 
scale_branch_lengths <- function(tree, mode_str="1") {
  tr <- tree
  if (is.null(tr$edge.length)) return(tr)
  ms <- tolower(as.character(mode_str))
  num <- suppressWarnings(as.numeric(ms))
  if (!is.na(num)) { tr$edge.length <- tr$edge.length * num; return(tr) }
  if (ms %in% c("log","log1p")) { tr$edge.length <- log1p(tr$edge.length); return(tr) }
  if (ms %in% c("sqrt")) { tr$edge.length <- sqrt(tr$edge.length); return(tr) }
  tr
}
nrps_tree_plot <- nrps_tree
pks_tree_plot  <- scale_branch_lengths(pks_tree, BR_PKS)

# 半径
tree_radius <- function(tr) {
  if (is.null(tr$edge.length)) return(max(node.depth(tr)))
  max(node.depth.edgelength(tr))
}
R_NRPS <- tree_radius(nrps_tree_plot)
R_PKS  <- tree_radius(pks_tree_plot)
ratio_pkstofix <- if (R_PKS > 0) R_NRPS / R_PKS else 1

# ===== 兼容绘制函数 =====
make_fan <- function(tree, df, open_angle, size_lw) {
  p <- ggtree(tree, layout = "circular", size = size_lw) %<+% df
  if (!is.null(open_angle) && is.finite(open_angle) && open_angle > 0) {
    p <- tryCatch(open_tree(p, angle = open_angle), error = function(e) {
      message("⚠ open_tree() failed: ", e$message, " — fallback full circle"); p
    })
  }
  if (SHOW_NODES) {
    p <- p + geom_tiplab(size=2, color="black") +
      geom_text2(aes(label=node), size=2, color="red", hjust=-0.2, vjust=-0.2)
  }
  p
}

# ===== PKS 树 =====
p1 <- make_fan(pks_tree_plot, pks_df, 0, LW_TR) +
  geom_tippoint(aes(fill=KS_Status), shape=21, size=PT_PKS, color="black") +
  scale_fill_manual(values=colors_ks, breaks=br_ks, na.translate=FALSE, name="PKS Pattern") +
  theme(legend.position="right")
.save_fig(paste0(OUT_TAG,"_PKS_tree"), p1, width_cm=W_CM, height_cm=H_CM, bg=BG)

# ===== NRPS 树 =====
p2 <- make_fan(nrps_tree_plot, nrps_df, 0, LW_TR) +
  geom_tippoint(aes(fill=Pattern_Status), shape=21, size=PT_NRP, color="black") +
  scale_fill_manual(values=colors_pat, breaks=br_pat, na.translate=FALSE, name="NRPS Pattern") +
  theme(legend.position="right")
.save_fig(paste0(OUT_TAG,"_NRPS_tree"), p2, width_cm=W_CM, height_cm=H_CM, bg=BG)

# ===== 堆叠图 =====
df_pat_ks <- combo %>% filter(!is.na(Pattern_Status), !is.na(KS_Status)) %>% count(Pattern_Status, KS_Status)
p_pat_ks <- ggplot(df_pat_ks, aes(x=Pattern_Status, y=n, fill=KS_Status)) +
  geom_bar(stat="identity", color="black", width=0.7, alpha=ALPHA_TILE) +
  scale_fill_manual(values=colors_ks, breaks=br_ks, na.translate=FALSE, name="PKS Pattern") +
  labs(title="Distribution of PKS Pattern within each NRPS Pattern", x="NRPS Pattern", y="Count") +
  theme_minimal(base_size=14)
.save_fig(paste0(OUT_TAG,"_Pattern_to_KS_stacked_count"), p_pat_ks, width_cm=18, height_cm=12, bg=BG)

df_ks_pat <- combo %>% filter(!is.na(Pattern_Status), !is.na(KS_Status)) %>% count(KS_Status, Pattern_Status)
p_ks_pat <- ggplot(df_ks_pat, aes(x=KS_Status, y=n, fill=Pattern_Status)) +
  geom_bar(stat="identity", color="black", width=0.7, alpha=ALPHA_TILE) +
  scale_fill_manual(values=colors_pat, breaks=br_pat, na.translate=FALSE, name="NRPS Pattern") +
  labs(title="Distribution of NRPS Pattern within each PKS Pattern", x="PKS Pattern", y="Count") +
  theme_minimal(base_size=14)
.save_fig(paste0(OUT_TAG,"_KS_to_Pattern_stacked_count"), p_ks_pat, width_cm=18, height_cm=12, bg=BG)

cat("✅ Done. 支持 --show_nodes=1 显示所有 tip 与内部节点编号。\n")
