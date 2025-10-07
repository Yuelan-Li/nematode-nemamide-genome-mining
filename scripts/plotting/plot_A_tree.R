#!/usr/bin/env Rscript 

# === 加载依赖库 ===
suppressPackageStartupMessages({
  library(ggtree)
  library(ggtreeExtra)
  library(treeio)
  library(ape)
  library(dplyr)
  library(ggplot2)
  library(ggnewscale)
  library(tibble)   # 为了使用 tibble()
})

# === 参数读取 ===
args <- commandArgs(trailingOnly = TRUE)
tree_file     <- args[1]
id2genus_file <- args[2]
output_svg    <- args[3]

# === 常量路径定义 ===
protein2species_file <- "/wormg/script/proteinID2species.txt"
genus_map_file       <- "/wormg/script/genus_map.txt"
a_ref_map_file       <- "/wormg/script/A_ref_map.txt"

# === 数据读取 ===
tree <- read.iqtree(tree_file)
tree@phylo <- unroot(tree@phylo)

id2genus_df  <- read.table(id2genus_file,       sep = "\t", col.names = c("ID","Genus"))
species_df   <- read.table(protein2species_file, sep = "\t", col.names = c("Protein_ID","Species"))
genus_map_df <- read.table(genus_map_file,      sep = "\t", col.names = c("Genus","Lifestyle","Clade","Order","Suborder"))
a_ref_df     <- read.table(a_ref_map_file,      sep = "\t", col.names = c("OriginalID","RefLabel"))

# ================= 提取 Protein_ID / Domain（含特例） =================
# 套用你给的原逻辑：std_pat / strict_pat / loose_pat + 命中后覆盖
# 只把 C 改为 A，并将捕获范围限定为 A2/A3/A4
std_pat    <- "^(PKS|NRPS)_(.+?)_(A\\d+)_\\d+-\\d+_.*"
strict_pat <- "^NRPS_augustus-CM075173\\.1-C-224550001-240072967-C-9950001-15522967-C-1-5572967-C-1-5572967-processed-gene-45\\.3-mRNA-1_A([234])_[0-9]+-[0-9]+(?:_.*)?$"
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
  message(">>> SPECIAL regex hits: strict=", sum(hit_strict), " ; loose=", sum(hit_loose))
  if (any(hit_any)) {
    df$Protein_ID[hit_any] <- sub("^(?:PKS|NRPS)_([^_]+)_.+$", "\\1", df$OriginalID[hit_any], perl = TRUE)
    df$Domain[hit_strict]  <- sub(strict_pat, "A\\1", df$OriginalID[hit_strict],  perl = TRUE)
    df$Domain[!hit_strict & hit_any] <- sub(loose_pat, "A\\1", df$OriginalID[!hit_strict & hit_any], perl = TRUE)
    message(">>> SPECIAL rows after override (top):")
    print(utils::head(df[hit_any, c("OriginalID","Protein_ID","Domain")], 8))
  }
  df
}

# === tip label 信息整理（两级优先级）===
tip_label_df <- extract_id_domain(tree@phylo$tip.label) %>%
  left_join(species_df, by = "Protein_ID") %>%
  mutate(
    Label1 = ifelse(!is.na(Species) & !is.na(Domain),
                    paste(Species, Domain, sep = "_"),
                    NA_character_)
  ) %>%
  left_join(a_ref_df, by = c("OriginalID")) %>%
  mutate(
    DisplayName = case_when(
      !is.na(Label1)   ~ Label1,
      !is.na(RefLabel) ~ RefLabel,
      TRUE             ~ OriginalID
    ),
    DisplayName = gsub("&", "&amp;", DisplayName),
    DisplayName = gsub("<", "&lt;",  DisplayName),
    DisplayName = gsub(">", "&gt;",  DisplayName)
  ) %>%
  left_join(id2genus_df,  by = c("OriginalID" = "ID")) %>%
  left_join(genus_map_df, by = "Genus") %>%
  distinct(OriginalID, .keep_all = TRUE)

# === 颜色配置 ===
domain_colors <- c("A1"="#1B9E77", "A2"="#D95F02", "A3"="#7570B3", "A4"="#E7298A", "A5"="#66A61E")

clade_colors <- c(
  "Enoplia"      = "#F39C12",
  "Dorylaimia"   = "#BC80BD",
  "Chromadoria"  = "#A6D854"
)

order_colors <- c(
  "Rhabditomorpha"      = "#E57373",
  "Tylenchomorpha"      = "#BA68C8",
  "Unassigned"          = "#B0BEC5",
  "Panagrolaimomorpha"  = "#FFD54F",
  "Spiruromorpha"       = "#64B5F6",
  "Trichinellida"       = "#A1887F",
  "Diplogasteromorpha"  = "#4FC3F7",
  "Ascaridomorpha"      = "#81C784",
  "Cephalobomoprha"     = "#F06292",
  "Monhysterida"        = "#FFF176",
  "Enoplida"            = "#7986CB",
  "Plectida"            = "#AED581",
  "Chromadorida"        = "#4DD0E1",
  "Mermithida"          = "#FFD180",
  "Araeolaimida"        = "#E0E0E0",
  "Bunonematomorpha"    = "#AEEA00",
  "Desmodorida"         = "#FF8A65",
  "Dioctophymatida"     = "#9575CD",
  "Dorylaimida"         = "#90A4AE",
  "Mononchida"          = "#A1887E",
  "Oxyuridomorpha"      = "#BA68C8",
  "Triplonchida"        = "#AED581"
)

suborder_colors <- c(
  "Rhabditina"     = "#D32F2F",
  "Spirurina"      = "#1976D2",
  "Tylenchina"     = "#388E3C",
  "Monhysterina"   = "#FBC02D",
  "Enoplida"       = "#5D4037",
  "Mermithida"     = "#F57C00",
  "Desmodorina"    = "#7B1FA2",
  "Dorylaimida"    = "#00796B",
  "Linhomoeina"    = "#455A64",
  "Trichinellida"  = "#C2185B",
  "Axonolaimoidea" = "#0097A7",
  "Chromadoroidea" = "#AFB42B",
  "Dioctophymatida"= "#6A1B9A",
  "Mononchida"     = "#8D6E63",
  "Plectina"       = "#43A047",
  "Triplonchida"   = "#0288D1"
)

lifestyle_colors <- c(
  "Animal-parasitic"="#E64B35",
  "Free-living"="#4DBBD5",
  "Plant-parasitic"="#00A087",
  "Entomopathogenic"="#F39C12",
  "Free-living/Entomopathogenic"="#AB47BC"
)

layout_mode <- "circular"

# === 可视化部分 ===
p <- ggtree(tree, layout = layout_mode) %<+% tip_label_df +
  geom_tiplab(
    aes(label = DisplayName, fill = Domain),
    geom = "label",
    size = 0.5, align = TRUE,
    label.padding = unit(0.10, "lines"),
    label.r = unit(0.08, "lines"),
    label.size = NA,
    color = "black",
    offset = 0.3,
    linetype = "dotted",
    line.color = "grey80",
    line.size = 0.1
  ) +
  scale_fill_manual(
    name = "Domain",
    values = domain_colors,
    na.value = "grey90",
    guide = guide_legend(order = 1,
                         override.aes = list(size = 6, shape = 22, color = "black"),
                         keywidth = unit(0.6, "cm"),
                         keyheight = unit(0.6, "cm"))
  ) +
  new_scale_fill() +
  geom_point(
    data = function(df) df[df$isTip, ],
    aes(y = y, x = x, fill = Lifestyle),
    shape = 21,
    size = 0.5,
    color = "black"
  ) +
  scale_fill_manual(
    name = "Lifestyle",
    values = lifestyle_colors,
    na.translate = FALSE,
    guide = guide_legend(order = 2,
                         override.aes = list(shape = 21, color = "black", size = 5))
  ) +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(
    geom = geom_tile,
    mapping = aes(y = y, x = 2, fill = Clade),
    width = 0.3,
    pwidth = 0.19,
    offset = 0.7,
    alpha = 0.6
  ) +
  scale_fill_manual(name = "Clade", values = clade_colors, na.value = "grey90", guide = guide_legend(order = 4)) +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(
    geom = geom_tile,
    mapping = aes(y = y, x = 1, fill = Order),
    width = 0.3,
    pwidth = 0.13,
    offset = -0.2,
    alpha = 0.6
  ) +
  scale_fill_manual(name = "Order", values = order_colors, na.value = "grey90", guide = guide_legend(order = 3)) +
  new_scale_fill() +
  ggtreeExtra::geom_fruit(
    geom = geom_tile,
    mapping = aes(y = y, x = 0, fill = Suborder),
    width = 0.3,
    pwidth = 0.11,
    offset = -0.075,
    alpha = 0.6
  ) +
  scale_fill_manual(name = "Suborder", values = suborder_colors, na.value = "grey90", guide = guide_legend(order = 5)) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.spacing.y = unit(0.2, "cm"),
    legend.background = element_rect(fill = alpha("white", 0.8)),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.12, linetype = "dotted"),
    panel.grid.minor = element_blank()
  )

# === 输出文件 ===
ggsave(output_svg, plot = p, width = 16, height = 12, dpi = 300)
