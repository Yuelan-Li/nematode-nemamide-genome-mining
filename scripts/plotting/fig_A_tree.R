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

# 需要：DIR_PAPER_DATA(), DIR_R_FIG(), save_fig(), fig_path(), .build_name()
source("src/R/fig_bootstrap.R")

# ================== CLI（与 C 域一致） ==================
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

  if (is.null(a_tree) || is.null(a_id2g)) {
    if (length(argv) < 3) {
      stop("Usage:\n",
           "  Rscript fig_A_tree.R <tree_file> <id2genus.tsv> <out_base> [manual_size]\n",
           "  OR\n",
           "  Rscript fig_A_tree.R --tree <tree_file> --id2genus <id2genus.tsv> --base <out_base> [--size <num>]\n",
           call. = FALSE)
    }
    a_tree <- argv[1]
    a_id2g <- argv[2]
    a_base <- if (is.null(a_base)) argv[3] else a_base
    a_size <- if (length(argv) >= 4 && is.null(a_size)) argv[4] else a_size
  }

  list(
    tree_file     = a_tree,
    id2genus_file = a_id2g,
    out_base_raw  = a_base,
    manual_size   = if (!is.null(a_size)) as.numeric(a_size) else NA_real_
  )
}

argv <- commandArgs(trailingOnly = TRUE)
cli  <- parse_cli(argv)

tree_file     <- cli$tree_file
id2genus_file <- cli$id2genus_file
out_base_raw  <- cli$out_base_raw
manual_size   <- cli$manual_size

# 统一输出基名
out_base <- tools::file_path_sans_ext(basename(out_base_raw))

# ================= 固定配置/外部表 =================
protein2species_file <- "/wormg/script/proteinID2species.txt"
genus_map_file       <- "/wormg/script/genus_map.txt"
a_ref_map_file       <- "/wormg/script/A_ref_map.txt"   # 第二列=公共分组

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

# ================= 读树 + 指定 drop =================
tr0 <- read.iqtree(tree_file)
phy <- unroot(tr0@phylo)
message(">>> Tree loaded. Tip count: ", length(phy$tip.label))

tips_to_drop <- c(
  "PKS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_A1_15012-15443_IPR000873",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_A2_15012-15443_IPR000873",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_A3_16009-16436_IPR000873",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_A4_17047-17496_IPR000873",
  "NRPS_augustus-JASANB010007114.1-processed-gene-0.8-mRNA-1_A5_18004-18521_IPR000873",
  "NRPS_augustus-NIUQ01000981.1-processed-gene-0.6-mRNA-1_A5_4425-4565_IPR000873",
  "NRPS_augustus-UYRV01000362.1-C-1-3739-processed-gene-0.1-mRNA-1_A2_356-793_IPR000873",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A2_479-1028_-",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A3_1933-2500_IPR000873",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A4_2985-3527_IPR000873",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A5_4018-4584_IPR000873",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A6_5093-5661_IPR000873",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A7_6153-6725_IPR000873",
  "NRPS_genemark-JAEHOM010000025.1-processed-gene-0.30-mRNA-1_A8_7668-8220_-",
  "NRPS_sp_P10378_ENTE_ECOLI_A2_5-532_IPR000873",
    "NRPS_tr_Q9FDB2_Q9FDB2_VIBCL_A2_6-534_IPR000873",
    "NRPS_sp_P40871_DHBE_BACSU_A2_7-529_IPR000873",
    "NRPS_tr_Q8CV01_Q8CV01_OCEIH_A2_7-534_IPR000873",
    "NRPS_tr_Q56950_Q56950_YERPE_A2_10-518_IPR000873",
    "NRPS_tr_Q9RFM9_Q9RFM9_PSEAI_A2_21-541_IPR000873",
    "NRPS_sp_Q9R9J1_MYCA_BACIU_A2_6-557_-",
    "NRPS_tr_Q50857_Q50857_MYXXA_A2_18-587_IPR000873",
    "NRPS_tr_Q9FB23_Q9FB23_9ACTN_A2_7-550_IPR000873",
    "NRPS_tr_Q9I157_Q9I157_PSEAE_A2_8-561_IPR000873"
)
present_to_drop <- intersect(tips_to_drop, phy$tip.label)
if (length(present_to_drop) > 0) {
  phy <- drop.tip(phy, present_to_drop)
  message(">>> Dropped tips: ", length(present_to_drop))
} else {
  message(">>> No specified tips found to drop.")
}
message(">>> Tip count after drop: ", length(phy$tip.label))

# ================= 外部表读取 =================
id2genus_df  <- safe_read(id2genus_file,        c("ID","Genus"))
species_df   <- safe_read(protein2species_file, c("Protein_ID","Species"))
genus_map_df <- safe_read(genus_map_file,       c("Genus","Lifestyle","Clade","Order","Suborder")) %>% distinct(Genus, .keep_all = TRUE)
a_ref_df     <- safe_read(a_ref_map_file,       c("OriginalID","Group"))   # Group=公共分组

# ================= 提取 Protein_ID / Domain（含特例） =================
std_pat    <- "^(PKS|NRPS)_(.+?)_(A\\d+)_\\d+-\\d+_.*"
strict_pat <- "^NRPS_augustus-CM075173\\.1-.*_A([234])_[0-9]+-[0-9]+.*$"
loose_pat  <- "^NRPS_augustus-CM075173\\.1-.*_A([234])_[0-9]+-[0-9]+.*$"

extract_id_domain <- function(labels) {
  df <- tibble(OriginalID = labels) %>%
    mutate(
      is_std     = grepl(std_pat, OriginalID) & !grepl("^GrsA", OriginalID),
      Domain     = ifelse(is_std, sub(std_pat, "\\3", OriginalID), NA_character_),
      Protein_ID = ifelse(is_std, sub(std_pat, "\\2", OriginalID), NA_character_)
    )
  hit_strict <- grepl(strict_pat, df$OriginalID, perl = TRUE)
  hit_loose  <- grepl(loose_pat,  df$OriginalID, perl = TRUE)
  hit_any    <- hit_strict | hit_loose
  if (any(hit_any)) {
    df$Protein_ID[hit_any] <- sub("^(?:PKS|NRPS)_([^_]+)_.+$", "\\1", df$OriginalID[hit_any], perl = TRUE)
    df$Domain[hit_strict]  <- sub(strict_pat, "A\\1", df$OriginalID[hit_strict],  perl = TRUE)
    df$Domain[!hit_strict & hit_any] <- sub(loose_pat, "A\\1", df$OriginalID[!hit_strict & hit_any], perl = TRUE)
  }
  df
}

meta_df <- extract_id_domain(phy$tip.label) %>%
  left_join(species_df, by = "Protein_ID") %>%
  left_join(id2genus_df,  by = c("OriginalID" = "ID")) %>%
  left_join(genus_map_df, by = "Genus") %>%
  left_join(a_ref_df,     by = "OriginalID") %>%
  mutate(IsPublic = !is.na(Group)) %>%
  filter(OriginalID %in% phy$tip.label) %>%
  distinct(OriginalID, .keep_all = TRUE)

message(">>> Tip label table rows: ", nrow(meta_df))
message(">>> Columns in meta_df: ", paste(names(meta_df), collapse = ", "))

# ================= fortify 坐标 + 父坐标 =================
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

# ================= 子集（保持 C 域风格） =================
# 你的样本（非公共）分支按 A1–A5 上色
tip_edges <- edges_df %>%
  filter(isTip, !IsPublic, !is.na(Domain), !is.na(parent.x), !is.na(parent.y)) %>%
  select(x, y, parent.x, parent.y, Domain)

# 公共库 tip（圆点）
public_tips <- edges_df %>%
  filter(isTip, IsPublic) %>%
  select(x, y, Group)

n_group <- length(unique(public_tips$Group))
tip_size <- if (!is.na(manual_size)) manual_size else if (n_group < 5) 4.5 else if (n_group >= 10) 2.5 else 3.5
message(">>> Public tips count: ", nrow(public_tips))
message(">>> Public groups: ", n_group)
message(">>> Tip size set to: ", tip_size)

# ================= 配色（不动） =================
domain_colors <- c(A1="#1B9E77", A2="#D95F02", A3="#7570B3", A4="#E7298A", A5="#66A61E")
public_colors <- c("beta-alanine" = "blue", "asparagine" = "red")

# ================= 绘图（无任何 label 图层） =================
p <- ggplot(edges_df) +
  geom_segment(aes(x = x, y = y, xend = parent.x, yend = parent.y),
               color = "black", linewidth = 0.2, lineend = "round") +
  geom_segment(data = tip_edges,
               aes(x = x, y = y, xend = parent.x, yend = parent.y, color = Domain),
               linewidth = 0.2, lineend = "round", show.legend = TRUE) +
  geom_point(data = public_tips,
             aes(x = x, y = y,
                 fill = ifelse(Group %in% names(public_colors), Group, "Other")),
             shape = 21, size = tip_size, color = "black", stroke = 0.3, show.legend = TRUE) +
  scale_color_manual(name = "Nematode A domains", values = domain_colors, na.value = NA) +
  scale_fill_manual(name = "Known A domains",
                    values = c(public_colors, "Other" = "grey80")) +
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

# ================= 保存（保持原样） =================
save_safe <- function(p, out_base, width = 16, height = 12) {
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  fig_id   <- .build_name(out_base)
  svg_path <- fig_path(paste0(fig_id, ".svg"))
  pdf_path <- fig_path(paste0(fig_id, ".pdf"))

  used_bootstrap <- FALSE
  if (exists("save_fig", mode = "function")) {
    try({
      save_fig(p, fig_id, width = width, height = height)
      used_bootstrap <- TRUE
    }, silent = TRUE)
  }

  if (!used_bootstrap) {
    message(">>> save_fig() unavailable or failed; using fallback ggsave().")
    ggplot2::ggsave(filename = svg_path, plot = p, width = width, height = height, dpi = 300)
    ggplot2::ggsave(filename = pdf_path, plot = p, width = width, height = height, device = "pdf")
    message(">>> Saved to R_fig: ", svg_path, " ; ", pdf_path)
  } else {
    message(">>> Saved via save_fig()")
  }
}

save_safe(p, out_base, width = 16, height = 12)
