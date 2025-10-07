#!/usr/bin/env Rscript
# ==== 单面板 HPLC (默认 5–20 min) ====

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

source("src/R/fig_bootstrap.R")  # DIR_*(), theme_paper(), save_fig()

# ---------- Args & defaults ----------
args <- commandArgs(trailingOnly = TRUE)
OUT_BASE      <- if (length(args) >= 1) args[1] else "fig_hplc_sample"
SAMPLE_IN     <- if (length(args) >= 2) args[2] else "CS34_EXTRACT_260nm.txt"
TITLE_SAMPLE  <- if (length(args) >= 3) args[3] else "Crude extract"
TOP_TITLE     <- if (length(args) >= 4) args[4] else "HPLC (EIC / UV)"
RT_MIN        <- if (length(args) >= 5) as.numeric(args[5]) else 5
RT_MAX        <- if (length(args) >= 6) as.numeric(args[6]) else 20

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

ymax_in_window <- function(df, xmin, xmax) {
  dfw <- df %>% filter(rt >= xmin, rt <= xmax)
  if (nrow(dfw) == 0) return(max(df$intensity, na.rm = TRUE))  # 回退
  max(dfw$intensity, na.rm = TRUE)
}

plot_chrom <- function(df, title_text, xmin, xmax) {
  xbreaks <- pretty(c(xmin, xmax), n = 6)
  y_max <- ymax_in_window(df, xmin, xmax)
  y_lim <- c(0, y_max * 1.05)

  ggplot(df, aes(x = rt, y = intensity)) +
    geom_line(linewidth = 0.35, color = "blue") +
    scale_x_continuous(limits = c(xmin, xmax),
                       breaks = xbreaks,
                       expand = ggplot2::expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = y_lim) +
    labs(title = title_text, x = "Retention Time (min)", y = NULL) +
    theme_paper() +
    theme(
      panel.grid        = element_blank(),
      panel.background  = element_blank(),
      panel.border      = element_blank(),
      axis.text.y       = element_blank(),
      axis.ticks.y      = element_blank(),
      axis.title.y      = element_blank(),
      plot.title        = element_text(hjust = 0, size = 12),
      axis.title.x      = element_text(size = 10),
      plot.margin       = margin(5.5, 8, 5.5, 5.5, unit = "pt")
    ) +
    ggtitle(paste0(TOP_TITLE, "\n", title_text))
}

# ---------- Run ----------
sample_df <- read_chrom(SAMPLE_IN)
p <- plot_chrom(sample_df, TITLE_SAMPLE, RT_MIN, RT_MAX)

# ---------- Export ----------
save_fig(p, name = OUT_BASE,               width = 15,   height = 6, units = "cm")

message(sprintf("[DONE] 单面板完成。RT窗口=%.2f–%.2f min。", RT_MIN, RT_MAX))
