#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(readxl)
})
source("src/R/fig_bootstrap.R")

`%||%` <- function(a,b) if (is.null(a) || length(a)==0) b else a
na_like <- function(x) {
  y <- trimws(as.character(x))
  is.na(x) | y=="" | toupper(y) %in% c("#N/A","NA","N/A")
}

# ============ CLI 参数 ============
args <- commandArgs(trailingOnly = TRUE)
xlsx_path <- if (length(args) >= 1 && nzchar(args[1])) args[1] else file.path(DIR_PAPER_DATA(), "nemamide_detection.xlsx")
base_name <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "fig_nemamide_detection_stacked"

# ============ 读表 & 分类 ============
read_sheet_clean <- function(path, sheet, method_label) {
  df <- as.data.table(readxl::read_xlsx(path, sheet = sheet))
  cn <- tolower(gsub("\\s+","_", names(df)))
  setnames(df, names(df), cn)
  genus_col <- intersect(c("genus","nemamidegenus","genus_name"), cn)[1]
  pks_col   <- intersect(c("pks_id","pks","pksid"), cn)[1]
  nrps_col  <- intersect(c("nrps_id","nrps","nrpsid"), cn)[1]
  setnames(df, c(genus_col, pks_col, nrps_col), c("Genus","PKS_ID","NRPS_ID"))

  df[, PKS_present  := !na_like(PKS_ID)]
  df[, NRPS_present := !na_like(NRPS_ID)]

  df_sum <- df[, .(
    PKS_present  = any(PKS_present),
    NRPS_present = any(NRPS_present)
  ), by = Genus][
    , Category := fifelse(PKS_present & NRPS_present, "pks-nrps",
                   fifelse(PKS_present & !NRPS_present, "pks-only",
                     fifelse(!PKS_present & NRPS_present, "nrps-only", NA_character_)))
  ][!is.na(Category)]

  df_sum[, Method := method_label]
  df_sum[]
}

dt_ncbi       <- read_sheet_clean(xlsx_path, sheet = 3, method_label = "NCBI")
dt_this_study <- read_sheet_clean(xlsx_path, sheet = 4, method_label = "This study")
dt_all <- rbindlist(list(dt_ncbi, dt_this_study), use.names = TRUE, fill = TRUE)

# ---- 把 Method 文案换成 Before / After，并固定顺序 ----
rename_map <- c("NCBI"="Before", "This study"="After")
dt_all[, Method := factor(rename_map[Method], levels = c("Before","After"))]

dt_counts <- dt_all[, .N, by = .(Method, Category)]
dt_counts[, Category := factor(Category, levels = c("pks-nrps","pks-only","nrps-only"))]
setorder(dt_counts, Method, Category)
totals <- dt_counts[, .(Total = sum(N)), by = Method]

# 动态 Y 轴上限（留 12–15% 顶部空白）
y_top <- ceiling(max(totals$Total) * 1.15)

# ============ 绘图 ============
p <- ggplot(dt_counts, aes(x = Method, y = N, fill = Category)) +
  geom_bar(stat = "identity", width = 0.55, color = "black") +
  geom_text(data = totals,
            aes(x = Method, y = Total, label = Total),
            vjust = -0.5, size = 4.2, inherit.aes = FALSE) +
  scale_y_continuous(limits = c(0, y_top), expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c("pks-nrps"="#66C2A5",
                               "pks-only"="#FC8D62",
                               "nrps-only"="#8DA0CB"),
                    breaks = c("pks-nrps","pks-only","nrps-only"),
                    labels = c("PKS+NRPS","PKS only","NRPS only")) +
  labs(x = NULL, y = "Number of genera detected", fill = NULL) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line  = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black"),
    axis.text  = element_text(color = "black"),
    legend.position = "bottom"
  ) +
  theme_paper() +
  theme(panel.grid = element_blank())

# ============ 图导出 ============
save_fig(p, base_name, width = 10, height = 10, units = "cm")

# ============ 数据导出 ============
out_dir <- file.path(DIR_PAPER_DATA(), "nemamide_detection_barplot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fwrite(dt_counts, file.path(out_dir, paste0(base_name, "_counts.tsv")),
       sep = "\t", quote = FALSE)
fwrite(dt_all[, .(Method, Genus, Category)],
       file.path(out_dir, paste0(base_name, "_genus_calls.tsv")),
       sep = "\t", quote = FALSE)

message("Counts & genus calls saved under: ", out_dir)
