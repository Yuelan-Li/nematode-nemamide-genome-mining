#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggtree)
  library(ggtreeExtra)
  library(treeio)
  library(ape)
  library(dplyr)
  library(ggplot2)
  library(ggnewscale)
  library(tibble)
  library(rlang)
  library(RColorBrewer)
})

source("src/R/fig_bootstrap.R")

# =============== CLI ===============
parse_cli <- function(argv) {
  get_kv <- function(key) {
    hit <- grep(paste0("^--", key, "="), argv, value = TRUE)
    if (length(hit) > 0) return(sub(paste0("^--", key, "="), "", hit[1]))
    i <- which(argv == paste0("--", key))
    if (length(i) > 0 && i < length(argv)) return(argv[i + 1])
    return(NULL)
  }
  a_tree       <- get_kv("tree")
  a_id2g       <- get_kv("id2genus")
  a_base       <- get_kv("base")
  a_size       <- get_kv("size")
  a_label_size <- get_kv("label_size")
  a_check      <- get_kv("check_id")
  a_keep_ids   <- get_kv("keep_id")
  a_force_ids  <- get_kv("force_id")
  if (is.null(a_tree) || is.null(a_id2g)) {
    if (length(argv) < 3) {
      stop("Usage:\n",
           "  Rscript fig_C_tree.R <tree_file> <id2genus.tsv> <out_base> [manual_size]\n",
           "  OR\n",
           "  Rscript fig_C_tree.R --tree <tree_file> --id2genus <id2genus.tsv> --base <out_base>\n",
           "                      [--size <num>] [--label_size <num>] [--check_id <tipid>]\n",
           "                      [--keep_id <id1,id2,...>] [--force_id <id1,id2,...>]\n",
           call. = FALSE)
    }
    a_tree <- argv[1]; a_id2g <- argv[2]
    a_base <- if (is.null(a_base)) argv[3] else a_base
    a_size <- if (length(argv) >= 4 && is.null(a_size)) argv[4] else a_size
  }
  split_csv <- function(x) if (!is.null(x) && nzchar(x)) trimws(strsplit(x, ",")[[1]]) else character(0)
  list(
    tree_file     = a_tree,
    id2genus_file = a_id2g,
    out_base_raw  = a_base,
    manual_size   = if (!is.null(a_size)) as.numeric(a_size) else NA_real_,
    label_size    = if (!is.null(a_label_size)) as.numeric(a_label_size) else 1.8,
    check_id      = a_check,
    keep_ids_cli  = split_csv(a_keep_ids),
    force_ids_cli = split_csv(a_force_ids)
  )
}

argv <- commandArgs(trailingOnly = TRUE)
cli  <- parse_cli(argv)

tree_file     <- cli$tree_file
id2genus_file <- cli$id2genus_file
out_base_raw  <- cli$out_base_raw
manual_size   <- cli$manual_size
label_size    <- cli$label_size
check_id      <- cli$check_id
keep_ids_cli  <- cli$keep_ids_cli
force_ids_cli <- cli$force_ids_cli

out_base <- tools::file_path_sans_ext(basename(out_base_raw))

# =============== 小工具 ===============
fix_id <- function(x) {
  x <- iconv(x, to = "UTF-8")
  x <- gsub("[\\ufeff\\u200B\\u200C\\u200D]", "", x)
  x <- gsub("[[:space:]]+$", "", x)
  x <- gsub("^\\s+|\\s+$", "", x)
  x
}

# =============== 外部配置 ===============
use_ref_first <- TRUE
protein2species_file <- "/wormg/script/proteinID2species.txt"
genus_map_file       <- "/wormg/script/genus_map.txt"
a_ref_map_file       <- "/wormg/script/A_ref_map.txt"

# 白名单 / 强制 ID（内置+CLI）
keep_always <- c("NRPS_augustus-BX284603.4-processed-gene-115.28-mRNA-1_C5_1713-1891_IPR001242")
force_ids   <- c("NRPS_augustus-BX284603.4-processed-gene-115.28-mRNA-1_C5_1713-1891_IPR001242")
keep_always <- unique(c(keep_always, keep_ids_cli))
force_ids   <- unique(c(force_ids, force_ids_cli))

# =============== 读树 & 清理 ===============
tr0 <- read.iqtree(tree_file)
phy <- tr0@phylo
message(">>> Tree loaded. Tip count: ", length(phy$tip.label))
if (!is.null(check_id)) message("[CHECK raw tree] ", check_id, " in tree: ", check_id %in% phy$tip.label)

tips_to_drop <- c(
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_C1_14495-14899_IPR001242",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_C2_14495-14899_IPR001242",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_C3_15512-15914_IPR001242",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_C4_16542-16947_IPR001242",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_C5_17570-17967_IPR001242",
  "NRPS_augustus-ML142792.1-processed-gene-11.37-mRNA-1_C4_1670-1831_IPR001242",
  "NRPS_augustus-UYRV01000362.1-C-1-3739-processed-gene-0.1-mRNA-1_C2_2-314_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C2_47-502_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C3_1089-1520_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C4_1528-1953_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C5_2570-3004_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C6_3598-4042_-",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C7_4673-5113_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C8_5735-6182_-",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C9_6791-7251_IPR001242",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_C10_7258-7692_IPR001242",
  "NRPS_genemark-JARPTA010000008.1-processed-gene-11.6-mRNA-1_C4_1804-1985_IPR001242",
  "NRPS_genemark-LM523169.1-processed-gene-5.12-mRNA-1_C4_2323-2398_-",
  "NRPS_genemark-SAUE01000373.1-processed-gene-0.34-mRNA-1_C5_4627-4685_-",
  "NRPS_maker-LIAE01006432.1-exonerate_est2genome-gene-0.106-mRNA-1_C3_1180-1781_IPR001242"
)
present_to_drop <- setdiff(intersect(tips_to_drop, phy$tip.label), keep_always)
if (length(present_to_drop) > 0) {
  phy <- drop.tip(phy, present_to_drop)
  message(">>> Dropped tips: ", length(present_to_drop))
} else message(">>> No specified tips found to drop.")
message(">>> Tip count after drop: ", length(phy$tip.label))

phy <- unroot(phy); message(">>> Tree unrooted.")

# =============== 外部表 ===============
safe_read <- function(path, cols, sep = "\t") {
  if (!file.exists(path)) {
    message(">>> WARN: file not found: ", path, " ; creating empty frame.")
    out <- as.data.frame(matrix(ncol = length(cols), nrow = 0)); names(out) <- cols; return(out)
  }
  df <- tryCatch(read.table(path, sep = sep, header = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = ""),
                 error = function(e) NULL)
  if (is.null(df)) {
    message(">>> WARN: failed reading file: ", path, " ; creating empty frame.")
    out <- as.data.frame(matrix(ncol = length(cols), nrow = 0)); names(out) <- cols; return(out)
  }
  if (ncol(df) < length(cols)) df[(ncol(df) + 1):length(cols)] <- NA
  names(df) <- cols
  df
}

id2genus_df <- safe_read(id2genus_file, c("ID","Genus")) %>%
  mutate(ID_clean = fix_id(ID), Genus = fix_id(Genus)) %>%
  distinct(ID_clean, .keep_all = TRUE)

species_df   <- safe_read(protein2species_file, c("Protein_ID","Species"))
genus_map_df <- safe_read(genus_map_file, c("Genus","Lifestyle","Clade","Order","Suborder")) %>%
  mutate(Genus = fix_id(Genus)) %>% distinct(Genus, .keep_all = TRUE)
a_ref_df     <- safe_read(a_ref_map_file, c("OriginalID","RefLabel"))

# =============== 提取ID/Domain（稳健正则） ===============
std_pat    <- "^(PKS|NRPS)_(.+)_(C\\d+)_\\d+-\\d+(?:_.*)?$"
strict_pat <- "^NRPS_augustus-CM075173\\.1-C-224550001-240072967-C-9950001-15522967-C-1-5572967-C-1-5572967-processed-gene-45\\.3-mRNA-1_C([2345])_[0-9]+-[0-9]+(?:_.*)?$"
loose_pat  <- "^NRPS_augustus-CM075173\\.1-.*_C([2345])_[0-9]+-[0-9]+.*$"

extract_id_domain <- function(labels) {
  df <- tibble(OriginalID = labels) %>%
    mutate(
      is_std     = grepl(std_pat, OriginalID) & !grepl("^GrsA", OriginalID),
      Domain     = ifelse(is_std, sub(std_pat, "\\3", OriginalID), NA_character_),
      Protein_ID = ifelse(is_std, sub(std_pat, "\\2", OriginalID), NA_character_)
    )
  hit_strict <- grepl(strict_pat, df$OriginalID, perl = TRUE)
  hit_loose  <- grepl(loose_pat,  df$OriginalID, perl = TRUE)
  if (sum(hit_strict) + sum(hit_loose) > 0) {
    df$Protein_ID[hit_strict | hit_loose] <- sub("^(?:PKS|NRPS)_([^_]+)_.+$", "\\1", df$OriginalID[hit_strict | hit_loose], perl = TRUE)
    df$Domain[hit_strict]  <- sub(strict_pat, "C\\1", df$OriginalID[hit_strict],  perl = TRUE)
    df$Domain[!hit_strict & hit_loose] <- sub(loose_pat, "C\\1", df$OriginalID[!hit_strict & hit_loose], perl = TRUE)
  }
  df
}

meta_df <- extract_id_domain(phy$tip.label) %>%
  mutate(CleanID = fix_id(OriginalID), Protein_ID = fix_id(Protein_ID)) %>%
  left_join(species_df, by = "Protein_ID") %>%
  left_join(a_ref_df,  by = "OriginalID") %>%
  mutate(
    Label_species = ifelse(!is.na(Species) & !is.na(Domain), paste(Species, Domain, sep = "_"), NA_character_),
    DisplayName   = dplyr::case_when(
      use_ref_first & !is.na(RefLabel) ~ RefLabel,
      !use_ref_first & !is.na(Label_species) ~ Label_species,
      !is.na(Label_species) ~ Label_species,
      !is.na(RefLabel) ~ RefLabel,
      TRUE ~ OriginalID
    )
  ) %>%
  left_join(id2genus_df %>% select(ID_clean, Genus), by = c("CleanID" = "ID_clean")) %>%
  left_join(genus_map_df, by = "Genus") %>%
  mutate( # Genus 兜底
    Genus = dplyr::case_when(
      !is.na(Genus) & Genus != "" ~ Genus,
      !is.na(Species) & Species != "" ~ sub("^([A-Za-z]+).*", "\\1", Species),
      TRUE ~ NA_character_
    )
  )

if (!("Lifestyle" %in% names(meta_df))) meta_df$Lifestyle <- NA_character_
meta_df <- meta_df %>% filter(OriginalID %in% phy$tip.label) %>% distinct(OriginalID, .keep_all = TRUE)

message(">>> Tip label table rows: ", nrow(meta_df))
if (!is.null(check_id)) {
  message("[CHECK meta_df] row for ", check_id, ":")
  print(meta_df %>% dplyr::filter(OriginalID == check_id))
}

# =============== fortify + 父坐标 ===============
tree_df <- ggtree::fortify(phy, layout = "equal_angle")
if (!"parent" %in% names(tree_df)) {
  pcol <- grep("^parent", names(tree_df), value = TRUE)[1]
  if (is.na(pcol)) stop("Cannot find parent column after fortify(). Columns: ", paste(names(tree_df), collapse = ", "))
  tree_df <- tree_df %>% rename(parent = !!sym(pcol))
}
nodes_basic <- tree_df %>% select(node, x, y)

edges_df <- tree_df %>%
  select(node, label, isTip, x, y, parent) %>%
  left_join(nodes_basic, by = c("parent" = "node"), suffix = c("", ".parent")) %>%
  rename(parent.x = x.parent, parent.y = y.parent)

tip_meta <- meta_df %>% transmute(label = OriginalID, Domain, Protein_ID, Species, DisplayName, Genus, Lifestyle, Clade, Order, Suborder)
edges_df <- edges_df %>% left_join(tip_meta, by = "label")

if (!is.null(check_id)) {
  message("[CHECK edges_df] ", check_id, " row:")
  print(edges_df %>% dplyr::filter(label == check_id) %>%
          dplyr::select(label, isTip, x, y, parent.x, parent.y, Domain, Genus))
}

# =============== 子集（线/点） ===============
tip_edges <- edges_df %>%
  filter(isTip, grepl("^(PKS|NRPS)_", label), !is.na(Domain), !is.na(parent.x), !is.na(parent.y)) %>%
  select(label, x, y, parent.x, parent.y, Domain)

public_tips <- edges_df %>%
  filter(isTip, !grepl("^(PKS|NRPS)_", label)) %>%
  mutate(Group = sub(".*_", "", label)) %>%
  select(x, y, Group)

# ===== FORCE 注入，确保线/点可见 =====
if (length(force_ids) > 0) {
  force_df <- edges_df %>%
    dplyr::filter(label %in% force_ids, isTip) %>%
    dplyr::mutate(
      Domain = dplyr::case_when(
        !is.na(Domain) ~ Domain,
        grepl("_(C\\d+)_\\d+-\\d+", label) ~ sub("^.*_(C\\d+)_\\d+-\\d+.*$", "\\1", label),
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::select(label, x, y, parent.x, parent.y, Domain)

  if (nrow(force_df) > 0) {
    tip_edges <- tip_edges %>% dplyr::filter(!label %in% force_df$label) %>%
      dplyr::bind_rows(force_df) %>% dplyr::distinct(label, .keep_all = TRUE)
    message("[FORCE] injected rows: ", paste(force_df$label, collapse = ", "))
  } else message("[FORCE] target id not present in edges_df (maybe not in tree or not isTip).")
}

# =============== tip size ===============
n_group <- length(unique(public_tips$Group))
tip_size <- if (!is.na(manual_size)) manual_size else if (n_group < 5) 4.5 else if (n_group >= 10) 2.5 else 3.5
message(">>> Tip size set to: ", tip_size)

# =============== 颜色 ===============
domain_colors <- c(C1="#1B9E77", C2="#D95F02", C3="#7570B3", C4="#E7298A", C5="#66A61E")

# =============== 基础绘图 ===============
p <- ggplot(edges_df) +
  geom_segment(aes(x = x, y = y, xend = parent.x, yend = parent.y),
               color = "black", linewidth = 0.2, lineend = "round") +
  geom_segment(data = tip_edges,
               aes(x = x, y = y, xend = parent.x, yend = parent.y, color = Domain),
               linewidth = 0.2, lineend = "round", show.legend = TRUE) +
  geom_point(data = tip_edges, aes(x = x, y = y, color = Domain),
             size = 0.6, stroke = 0, show.legend = FALSE) +
  geom_point(data = public_tips, aes(x = x, y = y, fill = Group),
             shape = 21, size = tip_size, color = "black", stroke = 0.3, show.legend = TRUE) +
  scale_color_manual(name = "Nematode C domains", values = domain_colors, na.value = NA) +
  scale_fill_brewer(palette = "Set1", name = "Known C domains") +
  guides(
    color = guide_legend(override.aes = list(shape = NA, linewidth = 2)),
    fill  = guide_legend(override.aes = list(shape = 21, size = tip_size, color = "black", stroke = 0.3))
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

# ===== 标出 FORCE 点（×）
if (length(force_ids) > 0) {
  mark_df <- tryCatch(tip_edges %>% dplyr::filter(label %in% force_ids), error = function(e) NULL)
  if (!is.null(mark_df) && nrow(mark_df) > 0) {
    p <- p + annotate("segment",
                      x = mark_df$x - 0.015, xend = mark_df$x + 0.015,
                      y = mark_df$y - 0.015, yend = mark_df$y + 0.015,
                      linewidth = 0.7, color = "black") +
             annotate("segment",
                      x = mark_df$x - 0.015, xend = mark_df$x + 0.015,
                      y = mark_df$y + 0.015, yend = mark_df$y - 0.015,
                      linewidth = 0.7, color = "black")
  }
}

# =============== 三属 + FORCE 的“径向”标签（主通道） ===============
target_genera <- c("Steinernema","Caenorhabditis","Pristionchus")
sel_tips <- edges_df %>%
  filter(
    isTip,
    (!is.na(Genus) & Genus %in% target_genera) | (label %in% force_ids),
    !is.na(parent.x), !is.na(parent.y)
  ) %>%
  mutate(Label_txt = dplyr::coalesce(DisplayName, label))

if (nrow(sel_tips) > 0) {
  x_span <- diff(range(tree_df$x, na.rm = TRUE)); y_span <- diff(range(tree_df$y, na.rm = TRUE))
  span   <- sqrt(x_span^2 + y_span^2)
  guide_len   <- span * 0.06
  label_nudge <- span * 0.02

  sel_tips <- sel_tips %>%
    mutate(
      vx = x - parent.x, vy = y - parent.y, vlen = sqrt(vx*vx + vy*vy),
      ux = ifelse(vlen > 0, vx / vlen, 0),  uy = ifelse(vlen > 0, vy / vlen, 0),
      end.x = x + ux * guide_len, end.y = y + uy * guide_len,
      lab.x = x + ux * (guide_len + label_nudge), lab.y = y + uy * (guide_len + label_nudge),
      angle = atan2(uy, ux) * 180 / pi, hjust = ifelse(ux >= 0, 0, 1)
    )

  p <- p + geom_segment(data = sel_tips,
                        aes(x = x, y = y, xend = end.x, yend = end.y),
                        linewidth = 0.3, lineend = "round", color = "grey20", inherit.aes = FALSE) +
           geom_text(data = sel_tips,
                     aes(x = lab.x, y = lab.y, label = Label_txt, angle = angle, hjust = hjust),
                     vjust = 0.5, size = label_size, inherit.aes = FALSE) +
           expand_limits(
             x = c(min(sel_tips$lab.x, na.rm = TRUE), max(sel_tips$lab.x, na.rm = TRUE)),
             y = c(min(sel_tips$lab.y, na.rm = TRUE), max(sel_tips$lab.y, na.rm = TRUE))
           )
}

# =============== 兜底：单独给 FORCE 但未进入 sel_tips 的ID 画标签（独立分支） ===============
if (length(force_ids) > 0) {
  still_miss <- setdiff(force_ids, sel_tips$label %||% character(0))
  if (length(still_miss) > 0) {
    message("[FALLBACK] labeling force_ids not in sel_tips: ", paste(still_miss, collapse = ", "))
    fb <- edges_df %>%
      dplyr::filter(label %in% still_miss, isTip, !is.na(parent.x), !is.na(parent.y)) %>%
      mutate(Label_txt = dplyr::coalesce(DisplayName, label))
    if (nrow(fb) > 0) {
      x_span <- diff(range(tree_df$x, na.rm = TRUE)); y_span <- diff(range(tree_df$y, na.rm = TRUE))
      span   <- sqrt(x_span^2 + y_span^2)
      guide_len   <- span * 0.06
      label_nudge <- span * 0.02
      fb <- fb %>%
        mutate(
          vx = x - parent.x, vy = y - parent.y, vlen = sqrt(vx*vx + vy*vy),
          ux = ifelse(vlen > 0, vx / vlen, 0),  uy = ifelse(vlen > 0, vy / vlen, 0),
          end.x = x + ux * guide_len, end.y = y + uy * guide_len,
          lab.x = x + ux * (guide_len + label_nudge), lab.y = y + uy * (guide_len + label_nudge),
          angle = atan2(uy, ux) * 180 / pi, hjust = ifelse(ux >= 0, 0, 1)
        )
      p <- p + geom_segment(data = fb,
                            aes(x = x, y = y, xend = end.x, yend = end.y),
                            linewidth = 0.3, lineend = "round", color = "grey20", inherit.aes = FALSE) +
               geom_text(data = fb,
                         aes(x = lab.x, y = lab.y, label = Label_txt, angle = angle, hjust = hjust),
                         vjust = 0.5, size = label_size, inherit.aes = FALSE) +
               expand_limits(
                 x = c(min(fb$lab.x, na.rm = TRUE), max(fb$lab.x, na.rm = TRUE)),
                 y = c(min(fb$lab.y, na.rm = TRUE), max(fb$lab.y, na.rm = TRUE))
               )
    }
  }
}

# =============== 保存 ===============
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
    message("Saved: ", svg_path); message("Saved: ", pdf_path)
  } else message(">>> Saved via save_fig()")
}

save_safe(p, out_base, width = 16, height = 12)
