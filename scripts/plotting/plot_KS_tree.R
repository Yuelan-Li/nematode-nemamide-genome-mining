#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggtree)
  library(treeio)
  library(ape)
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(rlang)
  library(grid)     # unit()
})

# ---------- CLI ----------
parse_cli <- function(argv){
  kv <- function(key){
    hit <- grep(paste0("^--", key, "="), argv, value = TRUE)
    if (length(hit) > 0) return(sub(paste0("^--", key, "="), "", hit[1]))
    i <- which(argv == paste0("--", key))
    if (length(i) > 0 && i < length(argv)) return(argv[i+1])
    NULL
  }
  if (length(argv) < 3 || substr(argv[1],1,2)=="--") {
    tree_file <- kv("tree"); id2g_file <- kv("id2genus"); out_svg <- kv("out")
    if (is.null(tree_file) || is.null(id2g_file) || is.null(out_svg)) {
      stop("Usage:\n  Rscript plot_KS_tree.R <tree_file> <id2genus.tsv> <output.svg>\n",
           "Options:\n",
           "  --label_text id|species   (default: species)\n",
           "  --label_size 0.7          --label_offset 0.35\n",
           "  --point_size 0.5          --drop_file FILE\n",
           call. = FALSE)
    }
  } else { tree_file <- argv[1]; id2g_file <- argv[2]; out_svg <- argv[3] }

  list(
    tree_file     = tree_file,
    id2genus_file = id2g_file,
    output_svg    = out_svg,
    label_text    = { x <- kv("label_text"); if (is.null(x)) "species" else tolower(x) },
    label_size    = if (!is.null(kv("label_size")))  as.numeric(kv("label_size"))  else 0.7,
    label_offset  = if (!is.null(kv("label_offset"))) as.numeric(kv("label_offset")) else 0.35,
    point_size    = if (!is.null(kv("point_size")))   as.numeric(kv("point_size"))   else 0.5,
    drop_file     = kv("drop_file")
  )
}

argv <- commandArgs(trailingOnly = TRUE)
cli  <- parse_cli(argv)

tree_file     <- cli$tree_file
id2genus_file <- cli$id2genus_file
output_svg    <- cli$output_svg
LABEL_TEXT    <- if (cli$label_text %in% c("id","species")) cli$label_text else "species"
LABEL_SIZE    <- cli$label_size
LABEL_OFFSET  <- cli$label_offset
POINT_SIZE    <- cli$point_size
DROP_FILE     <- cli$drop_file

# ---------- 外部表 ----------
protein2species_file <- "/wormg/script/proteinID2species.txt" # Protein_ID \t Species
ks_ref_map_file      <- "resources/KS_mapping.txt"            # OriginalID \t Group  (出现=公共参考)

safe_read <- function(path, cols, sep = "\t"){
  if (!file.exists(path)) {
    message(">>> WARN: file not found: ", path, " ; using empty frame.")
    df <- as.data.frame(matrix(ncol = length(cols), nrow = 0)); names(df) <- cols; return(df)
  }
  df <- tryCatch(read.table(path, sep = sep, header = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = ""),
                 error = function(e) NULL)
  if (is.null(df)) {
    message(">>> WARN: failed to read: ", path, " ; using empty frame.")
    df <- as.data.frame(matrix(ncol = length(cols), nrow = 0)); names(df) <- cols
  } else {
    if (ncol(df) < length(cols)) df[(ncol(df)+1):length(cols)] <- NA
    names(df) <- cols
  }
  df
}

# ---------- 读树 ----------
tr <- read.iqtree(tree_file)
phy <- unroot(tr@phylo)
message(">>> Tree loaded. Tip count: ", length(phy$tip.label))

# ---------- 内置 Drop 列表 + 可选外部清单 ----------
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
  "AetherobacterPUFA_KS03_iPKSPUFA"
)

to_drop <- tips_to_drop_builtin
if (!is.null(DROP_FILE) && file.exists(DROP_FILE)) {
  extra <- readLines(DROP_FILE, warn = FALSE) |> trimws()
  extra <- unique(extra[nchar(extra) > 0])
  to_drop <- unique(c(to_drop, extra))
}
present <- intersect(to_drop, phy$tip.label)
if (length(present) > 0){
  phy <- drop.tip(phy, present)
  message(">>> Dropped tips: ", length(present), " ; Tips left: ", length(phy$tip.label))
}

# ---------- 附加表 ----------
id2genus_df <- safe_read(id2genus_file,        c("ID","Genus"))
species_df  <- safe_read(protein2species_file, c("Protein_ID","Species"))
ks_ref_df   <- safe_read(ks_ref_map_file,      c("OriginalID","Group"))

# ---------- 解析 KS ----------
std_pat <- "^(PKS|NRPS)_(.+?)_(KS0?\\d+)_\\d+-\\d+_.*"
extract_id_domain <- function(labels){
  tibble(OriginalID = labels) %>%
    mutate(
      is_std     = grepl(std_pat, OriginalID),
      Domain     = ifelse(is_std, sub(std_pat, "\\3", OriginalID), NA_character_),
      Protein_ID = ifelse(is_std, sub(std_pat, "\\2", OriginalID), NA_character_)
    )
}

meta <- extract_id_domain(phy$tip.label) %>%
  left_join(species_df,  by = "Protein_ID") %>%
  left_join(id2genus_df, by = c("OriginalID" = "ID")) %>%
  left_join(ks_ref_df,   by = "OriginalID") %>%
  mutate(IsPublic = !is.na(Group)) %>%
  mutate(
    DisplayName = dplyr::case_when(
      tolower(LABEL_TEXT) == "id" ~ OriginalID,
      !is.na(Species) & !is.na(Domain) ~ paste(Species, Domain, sep = "_"),
      !is.na(Species) ~ Species,
      TRUE ~ OriginalID
    )
  ) %>%
  distinct(OriginalID, .keep_all = TRUE)

message(">>> Meta rows: ", nrow(meta))

# ---------- 画树并拿到节点坐标 ----------
p  <- ggtree(phy, layout = "circular")
td <- p$data
tdm <- td %>% left_join(meta, by = c("label" = "OriginalID"))
tips <- tdm %>% filter(isTip)

# 高亮：线虫(!IsPublic) 且 有 KS 域
lab_nema  <- tips %>% filter((!IsPublic | is.na(IsPublic)) & !is.na(Domain))
# 其他：其余 tip（也显示标签，但灰底）
lab_other <- tips %>% anti_join(lab_nema %>% select(node), by = "node")

# KS 调色板（仅对高亮层有用）
ks_levels <- paste0("KS", 1:12)
base_cols <- c("#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E",
               "#E6AB02","#A6761D","#666666","#1F78B4","#33A02C",
               "#6A3D9A","#FF7F00")
names(base_cols) <- ks_levels
present_dom <- sort(unique(na.omit(lab_nema$Domain)))
pal <- base_cols[intersect(ks_levels, present_dom)]
if (length(setdiff(present_dom, names(pal))) > 0) {
  extra <- setdiff(present_dom, names(pal))
  pal <- c(pal, setNames(hcl.colors(length(extra), "Set3"), extra))
}

# ---------- 图层 ----------
p <- p +
  geom_tippoint(data = tips, aes(x = x, y = y),
                shape = 21, size = POINT_SIZE, fill = "white", color = "black", stroke = 0.2)

if (nrow(lab_other) > 0) {
  p <- p + geom_tiplab(
    data  = lab_other,
    aes(x = x, y = y, label = DisplayName),
    geom  = "label", align = TRUE,
    size  = LABEL_SIZE,
    label.padding = unit(0.04, "lines"),
    label.r      = unit(0.06, "lines"),
    label.size   = NA,
    color = "black", fill = "grey92",
    offset = LABEL_OFFSET,
    linetype = "dotted", line.color = "grey80", line.size = 0.1,
    show.legend = FALSE
  )
}

if (nrow(lab_nema) > 0) {
  p <- p + geom_tiplab(
    data  = lab_nema,
    aes(x = x, y = y, label = DisplayName, fill = Domain),
    geom  = "label", align = TRUE,
    size  = LABEL_SIZE,
    label.padding = unit(0.08, "lines"),
    label.r      = unit(0.06, "lines"),
    label.size   = NA,
    color = "black",
    offset = LABEL_OFFSET,
    linetype = "dotted", line.color = "grey80", line.size = 0.1,
    show.legend = FALSE
  ) +
  scale_fill_manual(name = "Nematode KS domain", values = pal, drop = FALSE)
}

p <- p + theme(
  legend.position = "right",
  panel.background = element_blank()
)

# ---------- 导出“树上物理顺序”CSV ----------
# 以 y（角度顺序）优先、x 兜底保证稳定
tip_order <- tips %>%
  arrange(y, x) %>%
  transmute(
    idx = row_number(),
    OriginalID = label,
    DisplayName = DisplayName,
    x = x, y = y
  )

base_name <- sub("\\.svg$", "", basename(output_svg), ignore.case = TRUE)
out_dir   <- dirname(output_svg)
csv_path  <- file.path(out_dir, paste0(base_name, "_tip_order.csv"))
write.table(tip_order, file = csv_path, sep = ",", row.names = FALSE, col.names = TRUE, quote = TRUE)
message(">>> Exported tip order CSV: ", csv_path)

# ---------- 保存图 ----------
ggsave(output_svg, plot = p, width = 16, height = 12, dpi = 300)
message(">>> Saved: ", output_svg)
