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
kv_bool <- function(argv, key, default = TRUE) {
  v <- kv(argv, key, if (default) "true" else "false")
  tolower(v) %in% c("1","t","true","yes","y")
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

DROP_LC_BAR <- kv_bool(argv, "drop_lc_bar", TRUE)
MODE        <- tolower(kv(argv, "mode", "per_tip"))
OPEN_ANG    <- as.numeric(kv(argv, "open_angle", "0"))
DEG_PER     <- kv(argv, "deg_per_tip", NA); DEG_PER <- if (is.na(DEG_PER)) NA_real_ else as.numeric(DEG_PER)
MATCH_REF   <- tolower(kv(argv, "match_density", "nrps"))
KS_PAL      <- kv(argv, "ks_palette", "fixed")
BR_PKS      <- kv(argv, "branch_scale_pks", "1")
FLIP_AT_NRPS <- kv(argv, "flip_at_nrps", NA)
FLIP_AT_PKS  <- kv(argv, "flip_at_pks",  NA)
NRPS_COL_ARG <- kv(argv, "nrps_colors", NA)

# —— 新增：柱状图标注阈值（恢复你之前的功能） ——
ANNO_MIN      <- as.numeric(kv(argv, "anno_min", "0"))
ANNO_PROP_MIN <- as.numeric(kv(argv, "anno_prop_min", "0"))
ANNO_SIZE     <- as.numeric(kv(argv, "anno_size", "3.2"))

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

nrps_raw[] <- lapply(nrps_raw, function(x) if (is.character(x)) trimws(x) else x)
pks_raw[]  <- lapply(pks_raw,  function(x) if (is.character(x)) trimws(x) else x)

nrps_df <- nrps_raw %>%
  transmute(OriginalID, Genus, Pattern_Status, Lifestyle, Suborder) %>%
  mutate(across(everything(), as.character))
pks_df  <- pks_raw %>%
  transmute(OriginalID, Genus, KS_Status, Lifestyle, Suborder) %>%
  mutate(across(everything(), as.character))

# 属级交叉
nrps_genus <- nrps_df %>% select(Genus, Pattern_Status) %>% distinct()
pks_genus  <- pks_df  %>% select(Genus, KS_Status)     %>% distinct()
pks_df  <- pks_df  %>% left_join(nrps_genus, by="Genus")
nrps_df <- nrps_df %>% left_join(pks_genus,  by="Genus")

# —— 柱状图计数：只用 NRPS 侧去重（避免翻倍） ——
combo <- nrps_df %>% select(OriginalID, Pattern_Status, KS_Status) %>% distinct()

# ===== levels =====
pat_order   <- c("NRPS-1a","NRPS-1b","NRPS-2a","NRPS-2b","NRPS-2c")
lvl_pat_raw <- nrps_df$Pattern_Status %>% unique() %>% nn()
lvl_pat     <- mk_breaks(lvl_pat_raw, desired_order = pat_order)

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

# ===== 颜色（保持原逻辑） =====
default_nrps_cols <- c(
  "NRPS-1a"="#D55E00", "NRPS-1b"="#009E73", "NRPS-2a"="#CC79A7", "NRPS-2b"="#E69F00", "NRPS-2c"="#0072B2"
)
named_character <- function(n=0){ x <- character(n); names(x) <- character(n); x }
parse_color_map <- function(s){
  if (is.na(s) || !nzchar(s)) return(named_character(0))
  parts <- unlist(strsplit(s, "\\s*,\\s*"))
  kvs <- strsplit(parts, "\\s*:\\s*")
  kvs <- kvs[sapply(kvs, length) == 2]
  nm  <- vapply(kvs, `[[`, "", 1)
  val <- vapply(kvs, `[[`, "", 2)
  names(val) <- nm
  val
}
user_nrps_cols <- parse_color_map(NRPS_COL_ARG)

br_pat <- mk_breaks(levels(nrps_df$Pattern_Status), desired_order = pat_order)
br_ks  <- mk_breaks(levels(pks_df$KS_Status),       desired_order = ks_order)
br_ls  <- mk_breaks(levels(nrps_df$Lifestyle))
br_sub <- mk_breaks(levels(nrps_df$Suborder))

colors_pat <- setNames(rep("#BDBDBD", length(br_pat)), br_pat)
overlap_default <- intersect(names(default_nrps_cols), names(colors_pat))
colors_pat[overlap_default] <- default_nrps_cols[overlap_default]
if (length(user_nrps_cols)) {
  overlap_user <- intersect(names(user_nrps_cols), names(colors_pat))
  colors_pat[overlap_user] <- user_nrps_cols[overlap_user]
}
if (any(tolower(names(colors_pat))=="low-confidence")) colors_pat[tolower(names(colors_pat))=="low-confidence"] <- "#BDBDBD"

if (tolower(KS_PAL) == "fixed") {
  colors_ks_fixed <- c("PKS-a"="#ff7f0e","PKS-b"="#17becf","PKS-c"="#bcbd22","PKS-d"="#8c564b")
  colors_ks <- colors_ks_fixed[intersect(names(colors_ks_fixed), lvl_ks)]
  missing_ks <- setdiff(lvl_ks, names(colors_ks))
  if (length(missing_ks)>0) colors_ks <- c(colors_ks, setNames(rep("#bdbdbd", length(missing_ks)), missing_ks))
} else {
  pal_name <- match.arg(KS_PAL, c("Set1","Paired","Accent"))
  colors_ks <- if (length(lvl_ks)>0) .make_pal(lvl_ks, pal_name) else c()
}
colors_ls_fixed <- c(
  "Animal-parasitic"="#fdb462",
  "Free-living"="#80ced6",
  "Plant-parasitic"="#b3de69",
  "Entomopathogenic"="#ffdf80",
  "Free-living/Entomopathogenic"="#cab2d6"
)
missing_ls <- setdiff(lvl_ls, names(colors_ls_fixed))
colors_ls  <- if (length(missing_ls) > 0) c(colors_ls_fixed, .make_pal(missing_ls, "Pastel1")) else colors_ls_fixed
colors_sub <- c("Plectina"="#db6516ff","Rhabditina"="#D32F2F","Spirurina"="#1976D2","Tylenchina"="#388E3C")
.force_gray <- function(v){ if(length(v)==0) return(v); nm <- names(v); if(is.null(nm)) return(v); idx <- tolower(nm)=="low-confidence"; if(any(idx)) v[idx] <- "#BDBDBD"; v }
colors_pat <- .force_gray(colors_pat); colors_ks <- .force_gray(colors_ks); colors_ls <- .force_gray(colors_ls); colors_sub <- .force_gray(colors_sub)

# ===== 树 =====
nrps_tree <- read.tree(nrps_tree_file)
pks_tree  <- read.tree(pks_tree_file)

scale_branch_lengths <- function(tree, mode_str="1") {
  tr <- tree
  if (is.null(tr$edge.length)) return(tr)
  ms <- tolower(as.character(mode_str))
  num <- suppressWarnings(as.numeric(ms))
  if (!is.na(num)) { tr$edge.length <- tr$edge.length * num; attr(tr, "branch_scale_note") <- paste0("scale×", num); return(tr) }
  if (ms %in% c("log","log1p")) { tr$edge.length <- log1p(tr$edge.length); attr(tr, "branch_scale_note") <- "log1p"; return(tr) }
  if (ms %in% c("sqrt")) { tr$edge.length <- sqrt(tr$edge.length); attr(tr, "branch_scale_note") <- "sqrt"; return(tr) }
  attr(tr, "branch_scale_note") <- "none"; tr
}
children_of <- function(tr, node) tr$edge[tr$edge[,1] == as.integer(node), 2]
parse_nodes <- function(x){
  if (is.na(x)) return(integer(0))
  xs <- unlist(strsplit(x, "[;,]+"))
  xs <- suppressWarnings(as.integer(xs))
  xs[!is.na(xs)]
}
flip_tree_ancestors <- function(tr, flips){
  nodes <- parse_nodes(flips)
  done <- c()
  for (nd in nodes){
    kids <- children_of(tr, nd)
    if (length(kids) != 2) { warning(sprintf("⚠ 节点 %d 的子节点数=%d，需=2；跳过。", nd, length(kids))); next }
    before <- kids
    tr <- ape::rotate(tr, nd)
    after  <- children_of(tr, nd)
    message(sprintf("before flip@%d kids: %s | after: %s", nd, paste(before, collapse=","), paste(after, collapse=",")))
    done <- c(done, nd)
  }
  if (length(done)) message("✔ flipped at nodes: ", paste(done, collapse = ","))
  tr
}
nrps_tree <- flip_tree_ancestors(nrps_tree, FLIP_AT_NRPS)
pks_tree  <- flip_tree_ancestors(pks_tree,  FLIP_AT_PKS)

nrps_tree_plot <- nrps_tree
pks_tree_plot  <- scale_branch_lengths(pks_tree, BR_PKS)

tree_radius <- function(tr) if (is.null(tr$edge.length)) max(node.depth(tr)) else max(node.depth.edgelength(tr))
R_NRPS <- tree_radius(nrps_tree_plot)
R_PKS  <- tree_radius(pks_tree_plot)
ratio_pkstofix <- if (R_PKS > 0) R_NRPS / R_PKS else 1
message(sprintf(">>> radius: NRPS=%.3f, PKS=%.3f | thickness adjust for PKS = %.3f", R_NRPS, R_PKS, ratio_pkstofix))

n_nrps <- Ntip(nrps_tree_plot); n_pks <- Ntip(pks_tree_plot)
calc_open_by_per_tip <- function(n, d) max(0, 360 - n * d)
if (MODE == "per_tip") {
  if (is.na(DEG_PER)) stop("mode=per_tip 需要 --deg_per_tip=")
  OPEN_ANG_NRPS <- calc_open_by_per_tip(n_nrps, DEG_PER)
  OPEN_ANG_PKS  <- calc_open_by_per_tip(n_pks,  DEG_PER)
  mode_note <- sprintf("per_tip (deg_per_tip=%.3f)", DEG_PER)
} else if (MODE == "match_density") {
  ref <- match.arg(tolower(MATCH_REF), c("nrps","pks"))
  OPEN_REF <- OPEN_ANG
  if (ref == "nrps") {
    per_tip_ref  <- (360 - OPEN_REF) / n_nrps
    OPEN_ANG_NRPS <- OPEN_REF
    OPEN_ANG_PKS  <- calc_open_by_per_tip(n_pks, per_tip_ref)
  } else {
    per_tip_ref  <- (360 - OPEN_REF) / n_pks
    OPEN_ANG_PKS  <- OPEN_REF
    OPEN_ANG_NRPS <- calc_open_by_per_tip(n_nrps, per_tip_ref)
  }
  mode_note <- sprintf("match_density(ref=%s)", ref)
} else {
  OPEN_ANG_NRPS <- OPEN_ANG
  OPEN_ANG_PKS  <- OPEN_ANG
  mode_note <- sprintf("fixed (open_angle=%g)", OPEN_ANG)
}
message(sprintf(">>> tips: NRPS=%d, PKS=%d | open_angle: NRPS=%.2f°, PKS=%.2f° | mode=%s", n_nrps, n_pks, OPEN_ANG_NRPS, OPEN_ANG_PKS, mode_note))

BASE_PW   <- list(pat=0.10, ls=0.10, sub=0.10)
BASE_OFF  <- list(pat=0.30, ls=0.20, sub=0.20)
PW_PKS  <- lapply(BASE_PW,  function(v) v * ratio_pkstofix)
OFF_PKS <- lapply(BASE_OFF, function(v) v * ratio_pkstofix)

make_base_fan <- function(tree, df, open_angle, size_lw) {
  p <- ggtree(tree, layout = "circular", size = size_lw) %<+% df
  if (!is.null(open_angle) && is.finite(open_angle) && open_angle > 0) {
    p <- tryCatch(open_tree(p, angle = open_angle), error = function(e) {
      message("⚠ open_tree() failed: ", e$message, " — 将退回满圈"); p
    })
  }
  p
}

# ===== PKS 基础树 =====
p1 <- make_base_fan(pks_tree_plot, pks_df, OPEN_ANG_PKS, LW_TR)
if (!is.na(FLIP_AT_PKS)) {
  for (nd in parse_nodes(FLIP_AT_PKS)) {
    kids <- children_of(pks_tree_plot, nd)
    if (length(kids)==2) {
      p1 <- ggtree::flip(p1, kids[1], kids[2])
      message(sprintf("plot flip PKS at %d using kids (%d,%d)", nd, kids[1], kids[2]))
    }
  }
}
p1 <- p1 +
  geom_tippoint(aes(fill=KS_Status), shape=21, size=PT_PKS, color="black", alpha=ALPHA_TIP, na.rm=TRUE) +
  scale_fill_manual(values=colors_ks, breaks=br_ks, na.translate=FALSE, name="PKS Pattern") +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(geom=geom_tile, mapping=aes(y=OriginalID, x=1, fill=Pattern_Status),
                          width=1, height=1, pwidth=PW_PKS$pat, offset=OFF_PKS$pat,
                          color="black", linewidth=0.1, alpha=ALPHA_TILE, na.rm=TRUE) +
  scale_fill_manual(values=colors_pat, breaks=br_pat, na.translate=FALSE, name="NRPS Pattern") +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(geom=geom_tile, mapping=aes(y=OriginalID, x=2, fill=Lifestyle),
                          width=1, height=1, pwidth=PW_PKS$ls, offset=OFF_PKS$ls,
                          color="black", linewidth=0.1, alpha=ALPHA_TILE, na.rm=TRUE) +
  scale_fill_manual(values=colors_ls, breaks=br_ls, na.translate=FALSE, name="Lifestyle") +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(geom=geom_tile, mapping=aes(y=OriginalID, x=3, fill=Suborder),
                          width=1, height=1, pwidth=PW_PKS$sub, offset=OFF_PKS$sub,
                          color="black", linewidth=0.1, alpha=ALPHA_TILE, na.rm=TRUE) +
  scale_fill_manual(values=colors_sub, breaks=br_sub, na.translate=FALSE, name="Suborder") +
  theme(legend.position="right")
.save_fig(paste0(OUT_TAG,"_PKS_tree_fan_with_NRPS"), p1, width_cm=W_CM, height_cm=H_CM, bg=BG)

# ===== NRPS 基础树 =====
p2 <- make_base_fan(nrps_tree_plot, nrps_df, OPEN_ANG_NRPS, LW_TR)
if (!is.na(FLIP_AT_NRPS)) {
  for (nd in parse_nodes(FLIP_AT_NRPS)) {
    kids <- children_of(nrps_tree_plot, nd)
    if (length(kids)==2) {
      p2 <- ggtree::flip(p2, kids[1], kids[2])
      message(sprintf("plot flip NRPS at %d using kids (%d,%d)", nd, kids[1], kids[2]))
    }
  }
}
p2 <- p2 +
  geom_tippoint(aes(fill=Pattern_Status), shape=21, size=PT_NRP, color="black", alpha=ALPHA_TIP, na.rm=TRUE) +
  scale_fill_manual(values=colors_pat, breaks=br_pat, na.translate=FALSE, name="NRPS Pattern") +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(geom=geom_tile, mapping=aes(y=OriginalID, x=1, fill=KS_Status),
                          width=1, height=1, pwidth=BASE_PW$pat, offset=BASE_OFF$pat,
                          color="black", linewidth=0.1, alpha=ALPHA_TILE, na.rm=TRUE) +
  scale_fill_manual(values=colors_ks, breaks=br_ks, na.translate=FALSE, name="PKS Pattern") +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(geom=geom_tile, mapping=aes(y=OriginalID, x=2, fill=Lifestyle),
                          width=1, height=1, pwidth=BASE_PW$ls, offset=BASE_OFF$ls,
                          color="black", linewidth=0.1, alpha=ALPHA_TILE, na.rm=TRUE) +
  scale_fill_manual(values=colors_ls, breaks=br_ls, na.translate=FALSE, name="Lifestyle") +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(geom=geom_tile, mapping=aes(y=OriginalID, x=3, fill=Suborder),
                          width=1, height=1, pwidth=BASE_PW$sub, offset=BASE_OFF$sub,
                          color="black", linewidth=0.1, alpha=ALPHA_TILE, na.rm=TRUE) +
  scale_fill_manual(values=colors_sub, breaks=br_sub, na.translate=FALSE, name="Suborder") +
  theme(legend.position="right")
.save_fig(paste0(OUT_TAG,"_NRPS_tree_fan_with_PKS"), p2, width_cm=W_CM, height_cm=H_CM, bg=BG)

# ======= 柱状图：LC 画回来、ymax=40、柱宽一致、图宽=1.8*柱数+legend，且数值标签在各自段中央 =======
.rename_lc <- function(x_char) { x <- as.character(x_char); x[tolower(x)=="low-confidence"] <- "LC"; x }
.rename_lc_names <- function(v_named) { nms <- names(v_named); if (is.null(nms)) return(v_named); nms[tolower(nms)=="low-confidence"] <- "LC"; names(v_named)<-nms; v_named }

br_pat_bar <- .rename_lc(br_pat)
br_ks_bar  <- .rename_lc(br_ks)
colors_pat_bar <- .rename_lc_names(colors_pat)
colors_ks_bar  <- .rename_lc_names(colors_ks)

YMAX_BAR       <- 40
BAR_GEOM_WIDTH <- 0.7
BAR_WIDTH_CM   <- 1.8
LEGEND_W_CM    <- 6
BAR_H_CM       <- 12

## 图1：NRPS x KS（含 LC）
df_pat_ks <- combo %>%
  filter(!is.na(Pattern_Status), !is.na(KS_Status)) %>%
  mutate(Pattern_Status=factor(.rename_lc(Pattern_Status), levels=br_pat_bar),
         KS_Status=factor(.rename_lc(KS_Status), levels=br_ks_bar)) %>%
  count(Pattern_Status, KS_Status)

# —— 计算需要标注的段，并把 label 放在各自堆叠段的正中 ——
totals1 <- df_pat_ks %>% group_by(Pattern_Status) %>% summarise(total=sum(n), .groups="drop")
df_pat_ks_lab <- df_pat_ks %>%
  left_join(totals1, by="Pattern_Status") %>%
  mutate(prop = ifelse(total>0, n/total, 0),
         keep = (n >= ANNO_MIN) & (prop >= ANNO_PROP_MIN),
         label = ifelse(keep, as.character(n), NA_character_))

p_pat_ks <- ggplot(df_pat_ks, aes(x=Pattern_Status, y=n, fill=KS_Status)) +
  geom_bar(stat="identity", color="black", width=BAR_GEOM_WIDTH, alpha=ALPHA_TILE) +
  scale_x_discrete(drop=FALSE, limits=br_pat_bar) +
  scale_y_continuous(limits=c(0, YMAX_BAR), expand=expansion(mult=c(0,0))) +
  scale_fill_manual(values=colors_ks_bar, breaks=br_ks_bar, na.translate=FALSE, name="PKS Pattern") +
  labs(title="Distribution of PKS Pattern within each NRPS Pattern", x="NRPS Pattern", y="Count") +
  theme_minimal(base_size=14) +
  theme(panel.grid=element_blank(),
        panel.border=element_rect(color="black", fill=NA, linewidth=0.5)) +
  geom_text(
    data = df_pat_ks_lab,
    inherit.aes = FALSE,
    aes(x = Pattern_Status, y = n, label = label, group = KS_Status),
    position = position_stack(vjust = 0.5),
    size = ANNO_SIZE, color = "black", fontface = "bold", na.rm = TRUE
  )
width1_cm <- BAR_WIDTH_CM * length(br_pat_bar) + LEGEND_W_CM
.save_fig(paste0(OUT_TAG,"_NRPS_to_KS_stacked_count"), p_pat_ks, width_cm=width1_cm, height_cm=BAR_H_CM, bg=BG)

## 图2：PKS x NRPS（含 LC）
df_ks_pat <- combo %>%
  filter(!is.na(Pattern_Status), !is.na(KS_Status)) %>%
  mutate(Pattern_Status=factor(.rename_lc(Pattern_Status), levels=br_pat_bar),
         KS_Status=factor(.rename_lc(KS_Status), levels=br_ks_bar)) %>%
  count(KS_Status, Pattern_Status)

totals2 <- df_ks_pat %>% group_by(KS_Status) %>% summarise(total=sum(n), .groups="drop")
df_ks_pat_lab <- df_ks_pat %>%
  left_join(totals2, by="KS_Status") %>%
  mutate(prop = ifelse(total>0, n/total, 0),
         keep = (n >= ANNO_MIN) & (prop >= ANNO_PROP_MIN),
         label = ifelse(keep, as.character(n), NA_character_))

p_ks_pat <- ggplot(df_ks_pat, aes(x=KS_Status, y=n, fill=Pattern_Status)) +
  geom_bar(stat="identity", color="black", width=BAR_GEOM_WIDTH, alpha=ALPHA_TILE) +
  scale_x_discrete(drop=FALSE, limits=br_ks_bar) +
  scale_y_continuous(limits=c(0, YMAX_BAR), expand=expansion(mult=c(0,0))) +
  scale_fill_manual(values=colors_pat_bar, breaks=br_pat_bar, na.translate=FALSE, name="NRPS Pattern") +
  labs(title="Distribution of NRPS Pattern within each PKS Pattern", x="PKS Pattern", y="Count") +
  theme_minimal(base_size=14) +
  theme(panel.grid=element_blank(),
        panel.border=element_rect(color="black", fill=NA, linewidth=0.5)) +
  geom_text(
    data = df_ks_pat_lab,
    inherit.aes = FALSE,
    aes(x = KS_Status, y = n, label = label, group = Pattern_Status),
    position = position_stack(vjust = 0.5),
    size = ANNO_SIZE, color = "black", fontface = "bold", na.rm = TRUE
  )
width2_cm <- BAR_WIDTH_CM * length(br_ks_bar) + LEGEND_W_CM
.save_fig(paste0(OUT_TAG,"_KS_to_NRPS_stacked_count"), p_ks_pat, width_cm=width2_cm, height_cm=BAR_H_CM, bg=BG)

cat(sprintf("✅ Done. 数字已居中且不越界到其他柱；阈值 anno_min=%s, anno_prop_min=%s；ymax=%d；widths: %.1f / %.1f cm。\n",
            ANNO_MIN, ANNO_PROP_MIN, YMAX_BAR, width1_cm, width2_cm))
