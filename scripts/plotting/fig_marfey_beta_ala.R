#!/usr/bin/env Rscript
# ==== Marfey: β-Ala vs Nemamide E (EIC m/z=340) - no frames ====

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

source("src/R/fig_bootstrap.R")  # DIR_*(), theme_paper(), save_fig()

# ---------- Args & defaults ----------
args <- commandArgs(trailingOnly = TRUE)
OUT_BASE      <- if (length(args) >= 1) args[1] else "fig_marfey_beta_ala"
BETA_IN       <- if (length(args) >= 2) args[2] else "beta_ala_340.txt"
SAMPLE_IN     <- if (length(args) >= 3) args[3] else "nemE_340.txt"
TITLE_STD     <- if (length(args) >= 4) args[4] else "Standard: β-Alanine"
TITLE_SAMPLE  <- if (length(args) >= 5) args[5] else "Sample: Nemamide E"
TOP_TITLE     <- if (length(args) >= 6) args[6] else "EIC, [M–H]⁻, m/z = 340"

# ---------- Helpers ----------
resolve_path <- function(f) {
  if (grepl("/", f)) {
    if (file.exists(f)) return(f)
    f2 <- DIR_PAPER_DATA(f); if (file.exists(f2)) return(f2)
    stop(sprintf("[ERROR] 文件不存在: %s（也尝试：%s）", f, f2))
  }
  f_pd <- DIR_PAPER_DATA(f); if (file.exists(f_pd)) return(f_pd)
  if (file.exists(f)) return(f)
  stop(sprintf("[ERROR] 文件不存在: %s（尝试于 %s 与当前目录）", f, DIR_PAPER_DATA()))
}

read_chrom <- function(path_in) {
  f <- resolve_path(path_in)
  df <- tryCatch(read.delim(f, header = FALSE, stringsAsFactors = FALSE),
                 error = function(e) stop(sprintf("[ERROR] 读取失败 %s -> %s", f, e$message)))
  if (ncol(df) < 2) stop(sprintf("[ERROR] 文件列数不足(需>=2列): %s", f))
  df <- df[, 1:2, drop = FALSE]
  colnames(df) <- c("rt", "intensity")
  df$rt        <- suppressWarnings(as.numeric(df$rt))
  df$intensity <- suppressWarnings(as.numeric(df$intensity))
  n0 <- nrow(df)
  df <- df %>% filter(!is.na(rt), !is.na(intensity))
  if (nrow(df) == 0) stop(sprintf("[ERROR] 文件无有效数值数据: %s", f))
  if (nrow(df) < n0) message(sprintf("[WARN] %s: 移除了 %d 行非数值/缺失。", f, n0 - nrow(df)))
  if (all(df$intensity == 0)) df$intensity[1] <- 1
  df
}

beta_df <- read_chrom(BETA_IN)
neme_df <- read_chrom(SAMPLE_IN)

plot_chrom <- function(df, title_text) {
  ggplot(df, aes(x = rt, y = intensity)) +
    geom_line(linewidth = 0.35, color = "blue") +
    scale_x_continuous(
      limits = c(60, 75),
      breaks = seq(60, 75, 2.5),
      expand = ggplot2::expansion(mult = c(0, 0.02))  # 右侧留白，避免刻度被切
    ) +
    coord_cartesian(ylim = c(0, max(df$intensity, na.rm = TRUE) * 1.05)) +
    labs(title = title_text, x = "Retention Time (min)", y = NULL) +
    theme_paper() +
    theme(
      panel.grid   = element_blank(),
      panel.background = element_blank(),
      panel.border = element_blank(),          # ← 子图无边框
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank(),
      plot.title   = element_text(hjust = 0, size = 12),
      axis.title.x = element_text(size = 10),
      plot.margin  = margin(5.5, 8, 5.5, 5.5, unit = "pt")
    )
}

p1 <- plot_chrom(beta_df, TITLE_STD)
p2 <- plot_chrom(neme_df, TITLE_SAMPLE)

# 整张拼图：背景白、无描边
combined_plot <- (p1 / p2) +
  plot_annotation(
    title = TOP_TITLE,
    theme = theme(
      plot.title      = element_text(hjust = 0.5, size = 10),
      plot.background = element_rect(fill = "white", colour = NA)  # ← 整图无边框
    )
  )

# ---------- Export ----------
save_fig(combined_plot, name = OUT_BASE,              width = 9,   height = 12, units = "cm")

message("[DONE] Marfey β-Ala 图（全无边框）完成。")
