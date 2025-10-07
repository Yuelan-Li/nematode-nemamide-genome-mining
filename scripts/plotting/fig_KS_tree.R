#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggtree); library(ggtreeExtra); library(treeio); library(ape)
  library(dplyr);  library(ggplot2);     library(ggnewscale)
  library(tibble); library(rlang);       library(RColorBrewer)
  library(scales); library(ggrepel)
})

# 需要：DIR_PAPER_DATA(), DIR_R_FIG(), save_fig(), fig_path(), .build_name()
source("src/R/fig_bootstrap.R")

# ================== CLI ==================
parse_cli <- function(argv) {
  get_kv <- function(key) {
    hit <- grep(paste0("^--", key, "="), argv, value = TRUE)
    if (length(hit) > 0) return(sub(paste0("^--", key, "="), "", hit[1]))
    i <- which(argv == paste0("--", key))
    if (length(i) > 0 && i < length(argv)) return(argv[i + 1])
    return(NULL)
  }
  a_tree  <- get_kv("tree")
  a_id2g  <- get_kv("id2genus")
  a_base  <- get_kv("base")
  a_size  <- get_kv("size")
  a_maxg  <- get_kv("max_groups")
  a_lcols <- get_kv("legend_cols")
  a_markf <- get_kv("mark_file")
  a_dropf <- get_kv("drop_file")
  a_enumN <- get_kv("enum_all")
  a_enumR <- get_kv("enum_regex")
  a_range <- get_kv("enum_range")
  a_labelall <- get_kv("label_all")

  # 指定 Domain 与标签文字
  a_ldom <- get_kv("label_domain")
  a_ltxt <- get_kv("label_text")

  # 外环排布与控制参数
  a_lmode <- get_kv("label_mode")         # repel | ring
  a_lring <- get_kv("label_ring_offset")  # numeric
  a_lmin  <- get_kv("label_min_dy")       # numeric; 0~1 表示纵向跨度比例；>1 绝对坐标
  a_lsize <- get_kv("label_size")         # numeric

  if (is.null(a_tree) || is.null(a_id2g)) {
    if (length(argv) < 3) {
      stop("Usage:\n",
           "  Rscript fig_KS_tree.R --tree <tree> --id2genus <id2g> --base <out_base>\n",
           "                        [--size N] [--max_groups N] [--legend_cols N]\n",
           "                        [--mark_file FILE] [--drop_file FILE]\n",
           "                        [--enum_all N] [--enum_regex REGEX] [--enum_range start,end]\n",
           "                        [--label_all true|false]\n",
           "                        [--label_domain KS1[,KS2,...]] [--label_text idx|id]\n",
           "                        [--label_mode repel|ring] [--label_ring_offset 0.6]\n",
           "                        [--label_min_dy 0.05] [--label_size 1.2]\n",
           call. = FALSE)
    }
    a_tree <- argv[1]; a_id2g <- argv[2]
    a_base <- if (is.null(a_base)) argv[3] else a_base
    a_size <- if (length(argv) >= 4 && is.null(a_size)) argv[4] else a_size
    a_maxg <- if (length(argv) >= 5 && is.null(a_maxg)) argv[5] else a_maxg
    a_lcols<- if (length(argv) >= 6 && is.null(a_lcols)) argv[6] else a_lcols
  }

  parse_bool <- function(x, default=FALSE) {
    if (is.null(x)) return(default)
    x2 <- tolower(trimws(x)); x2 %in% c("1","true","t","yes","y")
  }
  parse_ltxt <- function(x) {
    if (is.null(x)) return("idx")
    x2 <- tolower(trimws(x)); if (x2 %in% c("id","idx")) x2 else "idx"
  }
  parse_lmode <- function(x) {
    if (is.null(x)) return("repel")
    x2 <- tolower(trimws(x)); if (x2 %in% c("repel","ring")) x2 else "repel"
  }

  list(
    tree_file     = a_tree,
    id2genus_file = a_id2g,
    out_base_raw  = a_base,
    manual_size   = if (!is.null(a_size))  as.numeric(a_size)  else NA_real_,
    max_groups    = if (!is.null(a_maxg))  as.integer(a_maxg)  else 20L,
    legend_cols   = if (!is.null(a_lcols)) as.integer(a_lcols) else 1L,
    mark_file     = a_markf,
    drop_file     = a_dropf,
    enum_all      = if (!is.null(a_enumN)) as.integer(a_enumN) else 0L,
    enum_regex    = a_enumR,
    enum_range    = a_range,
    label_all     = parse_bool(a_labelall, FALSE),
    label_domain  = a_ldom,
    label_text    = parse_ltxt(a_ltxt),
    label_mode    = parse_lmode(a_lmode),
    label_ring_offset = if (!is.null(a_lring)) as.numeric(a_lring) else 0.6,
    label_min_dy      = if (!is.null(a_lmin))  as.numeric(a_lmin)  else 0.0,
    label_size        = if (!is.null(a_lsize)) as.numeric(a_lsize) else NA_real_
  )
}

argv <- commandArgs(trailingOnly = TRUE)
cli  <- parse_cli(argv)

tree_file     <- cli$tree_file
id2genus_file <- cli$id2genus_file
out_base_raw  <- cli$out_base_raw
manual_size   <- cli$manual_size
MAX_GROUPS    <- cli$max_groups
LEGEND_COLS   <- cli$legend_cols
MARK_FILE     <- cli$mark_file
DROP_FILE     <- cli$drop_file
ENUM_ALL      <- cli$enum_all
ENUM_REGEX    <- cli$enum_regex
ENUM_RANGE    <- cli$enum_range
LABEL_ALL     <- cli$label_all
LABEL_DOMAIN  <- cli$label_domain
LABEL_TEXT    <- cli$label_text
LABEL_MODE    <- cli$label_mode
RING_OFFSET   <- cli$label_ring_offset
LABEL_MIN_DY  <- cli$label_min_dy
LABEL_SIZE    <- cli$label_size

# 统一输出基名
out_base <- tools::file_path_sans_ext(basename(out_base_raw))

# ================= 外部表路径 =================
protein2species_file <- "/wormg/script/proteinID2species.txt"
genus_map_file       <- "/wormg/script/genus_map.txt"
ks_ref_map_file      <- "resources/KS_mapping.txt"

# ================= 安全读表 =================
safe_read <- function(path, cols, sep = "\t") {
  if (!file.exists(path)) {
    message(">>> WARN: file not found: ", path, " ; creating empty frame.")
    out <- as.data.frame(matrix(ncol = length(cols), nrow = 0)); names(out) <- cols; return(out)
  }
  df <- tryCatch(
    read.table(path, sep = sep, header = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = ""),
    error = function(e) NULL
  )
  if (is.null(df)) {
    message(">>> WARN: failed reading file: ", path, " ; creating empty frame.")
    out <- as.data.frame(matrix(ncol = length(cols), nrow = 0)); names(out) <- cols; return(out)
  }
  if (ncol(df) < length(cols)) df[(ncol(df) + 1):length(cols)] <- NA
  names(df) <- cols
  df
}

# ================= 读树 =================
tr0 <- read.iqtree(tree_file)
phy <- unroot(tr0@phylo)
message(">>> Tree loaded. Tip count: ", length(phy$tip.label))

# === 要 drop 的点（保持你的清单） ===
tips_to_drop_builtin <- c(
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS1_61-542_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS2_1727-2146_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS3_3429-3847_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS4_5074-5485_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS5_6763-7173_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS6_8047-8539_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS7_9712-10132_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS8_11132-11548_IPR020841",
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_KS9_12820-13235_IPR020841",
  "PKS_augustus-OZ210592.1-processed-gene-221.21-mRNA-1_KS1_67-539_IPR020841",
  "PKS_augustus-OZ210592.1-processed-gene-221.21-mRNA-1_KS2_2509-2983_IPR020841",
  "PKS_augustus-OZ210592.1-processed-gene-221.21-mRNA-1_KS3_3870-4367_IPR020841",
  "PKS_augustus-NIUQ01000005.1-processed-gene-0.5-mRNA-1_KS4_3705-3872_IPR049490",
  "PKS_augustus-NIUQ01000005.1-processed-gene-0.5-mRNA-1_KS1_26-524_IPR020841",
  "PKS_augustus-NIUQ01000005.1-processed-gene-0.5-mRNA-1_KS2_1407-1905_IPR020841",
  "PKS_augustus-JABVXS010000126.1-processed-gene-0.10-mRNA-1_KS4_5269-5338_IPR049490",
  "PKS_augustus-UYRT01079870.1-processed-gene-0.1-mRNA-1_KS5_2562-2643_IPR049490",
  "alterochromide_KS02_arylpolyeneKSb",
  "flexirubin_KS05_typeII",
  "nonactin_KS01_noniterative",
  "asukamycin_KS02_typeII",
  "flexirubin_KS07_typeII",
  "flexirubin_KS02_typeII",
  "EscherichiaAPE_KS03_arylpolyeneKSb",
  "AliivibrioAPE_KS01_arylpolyeneKSb",
  "xanthomonadin_KS02_arylpolyeneKSb",
  "arcuflavin_KS02_arylpolyeneKSb",
  "streptophenazine_KS01_cisHybridKS",
  "zeamine_KS02_iPKSPUFA",
  "PseudoalteromonasPUFA_KS03_iPKSPUFA",
  "PhotobacteriumPUFA_KS03_iPKSPUFA",
  "ShewanellaPUFA_KS03_iPKSPUFA",
  "AetherobacterPUFA_KS03_iPKSPUFA",
  "MoritellaPUFA_KS03_iPKSPUFA","SchizochytriumPUFA_KS03_iPKSPUFA","thalassospiramide_KS02_transAT"
)
tips_to_drop_extra <- character(0)
if (!is.null(DROP_FILE) && file.exists(DROP_FILE)) {
  tips_to_drop_extra <- readLines(DROP_FILE, warn = FALSE) |> trimws()
  tips_to_drop_extra <- unique(tips_to_drop_extra[nchar(tips_to_drop_extra) > 0])
}
tips_to_drop <- unique(c(tips_to_drop_builtin, tips_to_drop_extra))
present_to_drop <- intersect(tips_to_drop, phy$tip.label)
missing_to_drop <- setdiff(tips_to_drop, present_to_drop)
if (length(present_to_drop) > 0) {
  phy <- drop.tip(phy, present_to_drop)
  message(">>> Dropped tips: ", length(present_to_drop))
  if (length(missing_to_drop) > 0) {
    message(">>> WARN not found (", length(missing_to_drop), "):")
    for (x in missing_to_drop) message("    - ", x)
  }
} else {
  message(">>> No specified tips found to drop.")
}
message(">>> Tip count after drop: ", length(phy$tip.label))

# ================= 外部表读取 =================
id2genus_df  <- safe_read(id2genus_file,        c("ID","Genus"))
species_df   <- safe_read(protein2species_file, c("Protein_ID","Species"))
genus_map_df <- safe_read(genus_map_file,       c("Genus","Lifestyle","Clade","Order","Suborder")) %>% distinct(Genus, .keep_all = TRUE)
ks_ref_df    <- safe_read(ks_ref_map_file,      c("OriginalID","Group"))

# ================= KS 解析 =================
std_pat <- "^(PKS|NRPS)_(.+?)_(KS0?\\d+)_\\d+-\\d+_.*"
extract_id_domain <- function(labels) {
  tibble(OriginalID = labels) %>%
    mutate(
      is_std     = grepl(std_pat, OriginalID),
      Domain     = ifelse(is_std, sub(std_pat, "\\3", OriginalID), NA_character_),
      Protein_ID = ifelse(is_std, sub(std_pat, "\\2", OriginalID), NA_character_)
    )
}

meta_df <- extract_id_domain(phy$tip.label) %>%
  left_join(species_df,  by = "Protein_ID") %>%
  left_join(id2genus_df, by = c("OriginalID" = "ID")) %>%
  left_join(genus_map_df, by = "Genus") %>%
  left_join(ks_ref_df,    by = "OriginalID") %>%
  mutate(IsPublic = !is.na(Group)) %>%
  filter(OriginalID %in% phy$tip.label) %>%
  distinct(OriginalID, .keep_all = TRUE)

message(">>> Tip label table rows: ", nrow(meta_df))

# ================= fortify 坐标 =================
tree_df <- ggtree::fortify(phy, layout = "equal_angle")
if (!"parent" %in% names(tree_df)) {
  pcol <- grep("^parent", names(tree_df), value = TRUE)[1]
  if (is.na(pcol)) stop("Cannot find parent column after fortify().")
  tree_df <- tree_df %>% rename(parent = !!sym(pcol))
}
nodes_basic <- tree_df %>% select(node, x, y)

edges_df <- tree_df %>%
  select(node, label, isTip, x, y, parent) %>%
  left_join(nodes_basic, by = c("parent" = "node"), suffix = c("", ".parent")) %>%
  rename(parent.x = x.parent, parent.y = y.parent) %>%
  left_join(meta_df %>% transmute(label = OriginalID, Domain, Group, IsPublic),
            by = "label")

# ============ 导出树序 ============
dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
fig_id   <- .build_name(out_base)
all_csv  <- file.path(DIR_R_FIG(), paste0(fig_id, "_all_tips.csv"))

all_tips_df <- edges_df %>%
  filter(isTip) %>%
  transmute(OriginalID = label, x, y) %>%
  distinct(OriginalID, .keep_all = TRUE) %>%
  arrange(y, x) %>% mutate(idx = row_number())

write.table(all_tips_df %>% select(idx, OriginalID, x, y),
            file = all_csv, sep = ",", row.names = FALSE, col.names = TRUE, quote = TRUE)
message(">>> Exported all tips index CSV (tree order): ", all_csv)

idx_lookup <- all_tips_df %>% select(OriginalID, idx)

# ================= 子集（画线、点） =================
tip_edges <- edges_df %>% filter(isTip, !IsPublic, !is.na(Domain), !is.na(parent.x), !is.na(parent.y)) %>%
  select(x, y, parent.x, parent.y, Domain)

public_raw <- edges_df %>% filter(isTip, IsPublic) %>% select(x, y, Group)

grp_freq <- public_raw %>% filter(!is.na(Group) & Group != "") %>% count(Group, sort = TRUE)
keep_groups <- if (nrow(grp_freq) > 0) grp_freq$Group[seq_len(min(nrow(grp_freq), MAX_GROUPS))] else character(0)

public_tips <- public_raw %>% mutate(Group2 = ifelse(is.na(Group) | Group == "" | !(Group %in% keep_groups), "Other", Group))

n_group <- length(setdiff(unique(public_tips$Group2), "Other"))
tip_size <- if (!is.na(manual_size)) manual_size else if (n_group < 5) 4.5 else if (n_group >= 10) 2.5 else 3.5
message(">>> Public tips (kept groups): ", n_group, " / ", length(unique(na.omit(public_raw$Group))))
message(">>> max_groups = ", MAX_GROUPS, " ; legend_cols = ", LEGEND_COLS)

# ================= 选择需要标注的点 =================
label_df <- NULL

if (isTRUE(LABEL_ALL)) {
  label_df <- edges_df %>% filter(isTip) %>%
    transmute(OriginalID = label, x, y) %>% distinct(OriginalID, .keep_all = TRUE)
} else {
  cand <- tibble(OriginalID = character(), x = numeric(), y = numeric())

  if (!is.null(MARK_FILE) && file.exists(MARK_FILE)) {
    mark_labels <- readLines(MARK_FILE, warn = FALSE) |> trimws()
    mark_labels <- unique(mark_labels[nchar(mark_labels) > 0])
    cand <- bind_rows(cand,
      edges_df %>% filter(isTip, label %in% mark_labels) %>%
        transmute(OriginalID = label, x, y) %>% distinct(OriginalID, .keep_all = TRUE))
  }

  if (!is.null(ENUM_REGEX) && nchar(ENUM_REGEX) > 0) {
    cand <- bind_rows(cand,
      edges_df %>% filter(isTip, grepl(ENUM_REGEX, label, perl = TRUE)) %>%
        transmute(OriginalID = label, x, y) %>% distinct(OriginalID, .keep_all = TRUE))
  }

  if (!is.na(ENUM_ALL) && ENUM_ALL > 0) {
    topN <- all_tips_df %>% arrange(idx) %>% slice_head(n = ENUM_ALL) %>% pull(OriginalID)
    cand <- bind_rows(cand,
      edges_df %>% filter(isTip, label %in% topN) %>%
        transmute(OriginalID = label, x, y) %>% distinct(OriginalID, .keep_all = TRUE))
  }

  if (!is.null(ENUM_RANGE) && nchar(ENUM_RANGE) > 0) {
    rng <- strsplit(ENUM_RANGE, ",")[[1]]
    if (length(rng) == 2) {
      start <- suppressWarnings(as.integer(trimws(rng[1]))); end <- suppressWarnings(as.integer(trimws(rng[2])))
      if (!is.na(start) && !is.na(end) && start >= 1 && end >= start) {
        max_idx <- nrow(all_tips_df)
        start <- max(1L, min(start, max_idx)); end <- max(1L, min(end, max_idx))
        slice_ids <- all_tips_df %>% arrange(idx) %>% slice(start:end) %>% pull(OriginalID)
        cand <- bind_rows(cand,
          edges_df %>% filter(isTip, label %in% slice_ids) %>%
            transmute(OriginalID = label, x, y) %>% distinct(OriginalID, .keep_all = TRUE))
        message(">>> enum_range applied (tree order): [", start, ",", end, "]")
      } else message(">>> WARN: invalid --enum_range; expected 'start,end'")
    } else message(">>> WARN: invalid --enum_range; expected 'start,end'")
  }

  if (!is.null(LABEL_DOMAIN) && nchar(trimws(LABEL_DOMAIN)) > 0) {
    doms <- strsplit(LABEL_DOMAIN, ",")[[1]] |> trimws(); doms <- doms[nchar(doms) > 0]
    if (length(doms) > 0) {
      cand <- bind_rows(cand,
        edges_df %>% filter(isTip, !IsPublic, !is.na(Domain), Domain %in% doms) %>%
          transmute(OriginalID = label, x, y) %>% distinct(OriginalID, .keep_all = TRUE))
      message(">>> label_domain: ", paste(doms, collapse = ", "))
    }
  }

  if (nrow(cand) > 0) label_df <- cand %>% distinct(OriginalID, .keep_all = TRUE)
}

# 贴上全局 idx + 最终文字（用标量 if，避免 ifelse 回收问题）
if (!is.null(label_df) && nrow(label_df) > 0) {
  label_df <- label_df %>% left_join(idx_lookup, by = "OriginalID") %>% arrange(idx)
  label_df <- label_df %>% mutate(lab = if (LABEL_TEXT == "id") as.character(OriginalID) else as.character(idx))

  marked_csv <- file.path(DIR_R_FIG(), paste0(fig_id, "_marked_labels.csv"))
  write.table(label_df %>% select(idx, OriginalID),
              file = marked_csv, sep = ",", row.names = FALSE, col.names = TRUE, quote = TRUE)
  message(">>> Marked label map saved: ", marked_csv, " ; label_mode=", LABEL_MODE)
}

# ================= 配色 =================
domain_levels <- sort(unique(na.omit(tip_edges$Domain)))
if (length(domain_levels) == 0) domain_levels <- c("KS1","KS2","KS3","KS4","KS5","KS6")
domain_colors <- setNames(hue_pal(l = 65, c = 100)(length(domain_levels)), domain_levels)

ug <- setdiff(sort(unique(public_tips$Group2)), "Other")
pub_pal <- if (length(ug) > 0) hue_pal(l = 70, c = 90)(length(ug)) else character(0)
names(pub_pal) <- ug
public_colors <- c(pub_pal, Other = "grey80")

# ================= 绘图主体 =================
p <- ggplot(edges_df) +
  geom_segment(aes(x = x, y = y, xend = parent.x, yend = parent.y),
               color = "black", linewidth = 0.2, lineend = "round") +
  geom_segment(data = tip_edges,
               aes(x = x, y = y, xend = parent.x, yend = parent.y, color = Domain),
               linewidth = 0.2, lineend = "round", show.legend = TRUE) +
  geom_point(data = public_tips,
             aes(x = x, y = y, fill = factor(Group2, levels = c(ug, "Other"))),
             shape = 21, size = tip_size, color = "black", stroke = 0.3, show.legend = TRUE) +
  scale_color_manual(name = "Nematode KS domains", values = domain_colors, na.value = NA) +
  scale_fill_manual(name = "Known KS references", values = public_colors, drop = FALSE) +
  guides(
    color = guide_legend(override.aes = list(shape = NA, linewidth = 2)),
    fill  = guide_legend(ncol = LEGEND_COLS, byrow = TRUE,
                         override.aes = list(shape = 21, size = tip_size, color = "black", stroke = 0.3))
  ) +
  theme(
    legend.position  = "right",
    plot.background  = element_blank(),
    plot.margin      = margin(10, 10, 10, 10),
    panel.background = element_blank(),
    panel.grid       = element_blank(),
    axis.text        = element_blank(),
    axis.ticks       = element_blank(),
    axis.title       = element_blank()
  )

# ================= 标注：repel 或 ring =================
if (!is.null(label_df) && nrow(label_df) > 0) {

  base_size <- if (!is.na(LABEL_SIZE)) LABEL_SIZE else if (LABEL_TEXT == "id") 1.0 else 1.4

  if (LABEL_MODE == "repel") {
    p <- p + ggrepel::geom_text_repel(
      data = label_df, mapping = aes(x = x, y = y, label = lab),
      inherit.aes = FALSE,
      size = base_size, color = "black", max.overlaps = Inf,
      segment.size = 0.15, box.padding = 0.02, point.padding = 0.02,
      min.segment.length = 0.05
    )
  } else {
    # ========== RING 外环 ==========
    x_max <- max(edges_df$x, na.rm = TRUE)
    ring_x <- x_max + RING_OFFSET

    ring_df <- label_df %>% arrange(y)

    # 将 label_min_dy 解释为比例(0~1)或绝对值(>1)
    y_span <- max(ring_df$y, na.rm = TRUE) - min(ring_df$y, na.rm = TRUE)
    dy_abs <- LABEL_MIN_DY
    if (!is.na(LABEL_MIN_DY) && LABEL_MIN_DY > 0 && LABEL_MIN_DY <= 1 && is.finite(y_span) && y_span > 0) {
      dy_abs <- LABEL_MIN_DY * y_span
    }
    if (!is.na(dy_abs) && dy_abs > 0) {
      kept <- logical(nrow(ring_df)); last_y <- -Inf
      for (i in seq_len(nrow(ring_df))) {
        if ((ring_df$y[i] - last_y) >= dy_abs) {
          kept[i] <- TRUE; last_y <- ring_df$y[i]
        }
      }
      ring_df <- ring_df[kept, , drop = FALSE]
      message(">>> ring thinning: kept ", nrow(ring_df), " / ", nrow(label_df),
              " labels (min_dy=", LABEL_MIN_DY, " -> abs=", signif(dy_abs,3), ")")
    }

    p <- p +
      geom_segment(
        data = ring_df,
        mapping = aes(x = x, y = y, xend = ring_x, yend = y),
        inherit.aes = FALSE,
        linewidth = 0.2, color = "grey40", lineend = "round"
      ) +
      geom_text(
        data = ring_df %>% mutate(tx = ring_x + 0.02),
        mapping = aes(x = tx, y = y, label = lab),
        inherit.aes = FALSE,
        size = base_size, hjust = 0, vjust = 0.5, color = "black"
      )
  }
}

# ================= 保存 =================
save_safe <- function(p, out_base, width = 16, height = 12) {
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  fig_id   <- .build_name(out_base)
  svg_path <- fig_path(paste0(fig_id, ".svg"))
  pdf_path <- fig_path(paste0(fig_id, ".pdf"))

  used_bootstrap <- FALSE
  if (exists("save_fig", mode = "function")) {
    try({ save_fig(p, fig_id, width = width, height = height); used_bootstrap <- TRUE }, silent = TRUE)
  }
  if (!used_bootstrap) {
    message(">>> save_fig() unavailable or failed; using fallback ggsave().")
    ggplot2::ggsave(filename = svg_path, plot = p, width = width, height = height, dpi = 300)
    ggplot2::ggsave(filename = pdf_path, plot = p, width = width, height = height, device = "pdf")
    message(">>> Saved to R_fig: ", svg_path, " ; ", pdf_path)
  } else message(">>> Saved via save_fig()")
}

save_safe(p, out_base, width = 16, height = 12)
