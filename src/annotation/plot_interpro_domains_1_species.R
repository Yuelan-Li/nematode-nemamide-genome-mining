#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(tools)
  library(svglite)
})

# ==== 参数 ====
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript plot_interpro_domains_by_genus.R <interproscan.tsv> <output.svg> [Species Name]")
}
interpro_file <- args[1]
output_file <- args[2]
species_name <- if (length(args) >= 3) args[3] else "Unknown species"

mapping_file <- "/wormg/20250829-nemamide_project/resources/domain_mapping.csv"
species_map_file <- "/wormg/20250829-nemamide_project/resources/proteinID2species.txt"
genus_map_file <- "/wormg/20250829-nemamide_project/resources/proteinID2genus.txt"

# ==== 创建输出目录 ====
dir_path <- dirname(output_file)
if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)

# ==== 读取 domain 映射表 ====
if (!file.exists(mapping_file)) {
  write_csv(data.frame(Database_ID = character(), InterPro_ID = character(), Domain_Group = character()), mapping_file)
}
domain_map <- read_csv(mapping_file, show_col_types = FALSE)

# ==== 读取物种和属名映射 ====
species_map <- if (file.exists(species_map_file)) {
  read_tsv(species_map_file, col_names = c("Protein_ID", "Species"), show_col_types = FALSE)
} else {
  data.frame(Protein_ID = character(), Species = character())
}
genus_map <- if (file.exists(genus_map_file)) {
  read_tsv(genus_map_file, col_names = c("Protein_ID", "Genus"), show_col_types = FALSE)
} else {
  data.frame(Protein_ID = character(), Genus = character())
}

# ==== 读取 InterProScan 数据 ====
column_names <- c(
  "Protein_ID", "Hash", "Length", "Database_Type", "Database_ID",
  "Domain_Description", "Start", "End", "Score", "Is_Hypothetical",
  "Date", "InterPro_ID", "Functional_Description"
)
data <- read_tsv(interpro_file, col_names = column_names, show_col_types = FALSE, comment = "")

# ==== 匹配 Domain_Group ====
data <- data %>%
  mutate(
    Database_ID = trimws(Database_ID),
    InterPro_ID = trimws(InterPro_ID),
    InterPro_ID = ifelse(is.na(InterPro_ID) | InterPro_ID == "", "-", InterPro_ID)
  ) %>%
  left_join(domain_map, by = c("Database_ID", "InterPro_ID"), relationship = "many-to-many")

# ==== 自动添加缺失项 ====
missing <- data %>% filter(is.na(Domain_Group)) %>% select(Database_ID, InterPro_ID) %>% distinct()
if (nrow(missing) > 0) {
  cat("⚠️  Missing entries added to mapping file:\n")
  print(missing)
  missing <- missing %>% mutate(Domain_Group = "")
  domain_map <- bind_rows(domain_map, missing) %>% distinct()
  tryCatch({
    write_csv(domain_map, mapping_file)
    cat("✅ domain_mapping.csv updated.\n")
  }, error = function(e) {
    cat("❌ Write failed. Check permissions.\n")
    stop(e)
  })
  data <- data %>%
    select(-Domain_Group) %>%
    left_join(domain_map, by = c("Database_ID", "InterPro_ID"), relationship = "many-to-many")
}

# ==== 设定 Domain_Group 层级 ====
domain_levels <- c(
  "KS", "AT", "A", "DH", "C", "KR", "ACP/PCP", "TE",
  "Aminotransferase", "SDR", "ER", "ECH", "TR", "Monooxygenase",
  "Dioxygenase", "Oxidoreductase", "Methyltransferase", "Unclassified"
)
data <- data %>%
  mutate(
    Domain_Group = ifelse(is.na(Domain_Group) | Domain_Group == "", "Unclassified", Domain_Group),
    Domain_Group = factor(Domain_Group, levels = domain_levels)
  )

# ==== 生成蛋白信息并排序 ====
length_data <- data %>%
  select(Protein_ID, Length) %>% distinct() %>%
  left_join(species_map, by = "Protein_ID") %>%
  left_join(genus_map, by = "Protein_ID") %>%
  mutate(
    Species = ifelse(is.na(Species), "Unknown", Species),
    Genus = ifelse(is.na(Genus), "Unknown", Genus)
  ) %>%
  arrange(Genus, Protein_ID) %>%
  mutate(
    Label = Protein_ID,
    y = rev(seq_len(n()))
  )

# ==== 对齐参考点 ====
align_at <- data %>%
  filter(Domain_Group == "AT", !is.na(Start)) %>%
  mutate(Start = as.numeric(Start), Length = as.numeric(Length)) %>%
  filter(Start >= Length * 0.5) %>%
  group_by(Protein_ID) %>%
  summarise(AT_Align = max(Start), .groups = "drop")

align_c <- data %>%
  filter(Domain_Group == "C", !is.na(Start)) %>%
  mutate(Start = as.numeric(Start)) %>%
  group_by(Protein_ID) %>%
  summarise(C_Align = min(Start), .groups = "drop")

align_all <- length_data %>%
  left_join(align_at, by = "Protein_ID") %>%
  left_join(align_c, by = "Protein_ID") %>%
  mutate(
    Align_Pos = coalesce(AT_Align, C_Align, 0)
  ) %>%
  select(Protein_ID, Align_Pos, y, Label, Length) %>%
  rename(Protein_Length = Length)

# ==== 合并坐标 ====
data <- data %>%
  left_join(align_all, by = "Protein_ID", relationship = "many-to-many") %>%
  mutate(
    Start_aligned = as.numeric(Start) - Align_Pos,
    End_aligned = as.numeric(End) - Align_Pos,
    Length_aligned = Protein_Length - Align_Pos
  )

# ==== 设置绘图顺序 ====
data <- data %>% arrange(ifelse(Domain_Group == "Unclassified", 0, 1))

# ==== 配色方案 ====
domain_colors <- c(
  "KS" = "#E41A1C", "AT" = "#377EB8", "A" = "#4DAF4A", "DH" = "#984EA3",
  "C" = "#FF7F00", "KR" = "#FFFF90", "ACP/PCP" = "grey", "TE" = "#F781BF",
  "Aminotransferase" = "#a2c2d6", "ER" = "#66C2A5", "ECH" = "#AAED12",
  "TR" = "#8DA0CB", "SDR" = "#FDC086", "Monooxygenase" = "#FFD700", 
  "Dioxygenase" = "#80CBC4", "Oxidoreductase" = "#FDC086", "Methyltransferase" = "#E6A9EC", 
  "Unclassified" = "white"
)

# ==== 图像尺寸计算 ====
n_proteins <- n_distinct(align_all$Protein_ID)
protein_height <- 0.4
legend_nrow <- 2
legend_height <- 0.6 * legend_nrow + 0.2
plot_height <- min(max(3, n_proteins * protein_height + legend_height), 50)

# ==== 绘图 ====
p <- ggplot() +
  geom_segment(
    data = align_all,
    aes(x = 0 - Align_Pos, xend = Protein_Length - Align_Pos, y = y, yend = y),
    color = "black", linewidth = 0.4
  ) +
  geom_rect(
    data = data,
    aes(
      xmin = Start_aligned, xmax = End_aligned,
      ymin = y - 0.3, ymax = y + 0.3,
      fill = Domain_Group
    ),
    color = "black", linewidth = 0.2
  ) +
  scale_y_continuous(
    breaks = align_all$y,
    labels = align_all$Label,
    expand = c(0, 0)
  ) +
  scale_fill_manual(values = domain_colors, drop = FALSE) +
  labs(x = NULL, y = NULL, title = species_name, fill = NULL) +
  coord_cartesian(ylim = c(min(align_all$y) - 0.5, max(align_all$y) + 0.5)) +
  guides(fill = guide_legend(nrow = legend_nrow, byrow = TRUE)) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 9),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    plot.margin = margin(0, 10, 0, 10),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 7),
    legend.key.height = unit(6, "pt"),
    legend.key.width = unit(12, "pt")
  )

# ==== 保存图像 ====
ggsave(output_file,
  plot = p,
  width = 12,
  height = plot_height,
  dpi = 300,
  bg = "white",
  device = "svg",
  limitsize = FALSE
)
