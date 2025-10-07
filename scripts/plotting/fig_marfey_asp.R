#!/usr/bin/env Rscript
# ==== Marfey (Asp): L/D standards + variable samples; CLI-defined titles ====

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

source("src/R/fig_bootstrap.R")  # DIR_*(), theme_paper(), save_fig()

# ------------------------ 参数解析 ------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("用法: Rscript scripts/plotting/fig_marfey_asp.R <out_base> <stdL> <stdD> [sample1] [sample2] [title_L] [title_D] [title_s1] [title_s2] [top_title]")
}
OUT_BASE <- args[1]
stdL_in  <- args[2]
stdD_in  <- args[3]

rest <- args[-(1:3)]

looks_like_file <- function(x) grepl("\\.txt$", x, ignore.case = TRUE) || grepl("/", x)

# 解析样本文件（最多2个）
sample_in <- character(0)
while (length(rest) > 0 && looks_like_file(rest[1]) && length(sample_in) < 2) {
  sample_in <- c(sample_in, rest[1])
  rest <- rest[-1]
}

# 剩余即为标题（最多5个，按顺序：L, D, s1, s2, top）
titles <- rest
get_title <- function(idx, default) if (length(titles) >= idx && nzchar(titles[idx])) titles[idx] else default

# ------------------------ 路径解析 ------------------------
resolve_path <- function(f) {
  if (grepl("/", f)) {                      # 绝对或相对路径
    if (file.exists(f)) return(f)
    f2 <- DIR_PAPER_DATA(f); if (file.exists(f2)) return(f2)
    stop(sprintf("[ERROR] 文件不存在: %s（也尝试：%s）", f, f2))
  }
  f_pd <- DIR_PAPER_DATA(f); if (file.exists(f_pd)) return(f_pd)
  if (file.exists(f)) return(f)
  stop(sprintf("[ERROR] 文件不存在: %s（尝试于 %s 与当前目录）", f, DIR_PAPER_DATA()))
}

STD_L_PATH <- resolve_path(stdL_in)
STD_D_PATH <- resolve_path(stdD_in)
SAMPLE_PATHS <- lapply(sample_in, resolve_path)

# ------------------------ 标题 ------------------------
TITLE_L   <- get_title(1, "Standard: L-Aspartic acid")
TITLE_D   <- get_title(2, if (grepl("DL", basename(STD_D_PATH), ignore.case = TRUE)) "Standard: DL-Aspartic acid" else "Standard: D-Aspartic acid")
TITLE_S1  <- get_title(3, if (length(SAMPLE_PATHS) >= 1) paste0("Sample: ", sub("\\.txt$", "", basename(SAMPLE_PATHS[[1]]))) else "")
TITLE_S2  <- get_title(4, if (length(SAMPLE_PATHS) >= 2) paste0("Sample: ", sub("\\.txt$", "", basename(SAMPLE_PATHS[[2]]))) else "")
TOP_TITLE <- get_title(5, "EIC, [M–H]⁻, m/z = 384")

# ------------------------ IO ------------------------
read_chrom <- function(path_in) {
  f <- path_in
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

# ------------------------ 绘图函数 ------------------------
plot_chrom <- function(df, title_text) {
  ggplot(df, aes(x = rt, y = intensity)) +
    geom_line(linewidth = 0.35, color = "blue") +
    scale_x_continuous(
      limits = c(50, 65),
      breaks = seq(50, 65, 2.5),
      expand = ggplot2::expansion(mult = c(0, 0.02))   # 右侧留白，防刻度被切
    ) +
    coord_cartesian(ylim = c(0, max(df$intensity, na.rm = TRUE) * 1.05)) +
    labs(title = title_text, x = "Retention Time (min)", y = NULL) +
    theme_paper() +
    theme(
      panel.grid      = element_blank(),
      panel.background= element_blank(),
      panel.border    = element_blank(),                 # 全无边框
      axis.text.y     = element_blank(),
      axis.ticks.y    = element_blank(),
      axis.title.y    = element_blank(),
      plot.title      = element_text(hjust = 0, size = 12),
      axis.title.x    = element_text(size = 10),
      plot.margin     = margin(5.5, 8, 5.5, 5.5, unit = "pt")
    )
}

# ------------------------ 生成面板 ------------------------
plots <- list()
plots[[length(plots)+1]] <- plot_chrom(read_chrom(STD_L_PATH), TITLE_L)
plots[[length(plots)+1]] <- plot_chrom(read_chrom(STD_D_PATH), TITLE_D)

if (length(SAMPLE_PATHS) >= 1) plots[[length(plots)+1]] <- plot_chrom(read_chrom(SAMPLE_PATHS[[1]]), TITLE_S1)
if (length(SAMPLE_PATHS) >= 2) plots[[length(plots)+1]] <- plot_chrom(read_chrom(SAMPLE_PATHS[[2]]), TITLE_S2)

n_panels <- length(plots)

# 单列，强制等高；整图无边框
combined_plot <- wrap_plots(plotlist = plots, ncol = 1) +
  plot_layout(heights = rep(1, n_panels)) +
  plot_annotation(
    title = TOP_TITLE,
    theme = theme(
      plot.title      = element_text(hjust = 0.5, size = 10),
      plot.background = element_rect(fill = "white", colour = NA)
    )
  )

# ------------------------ 导出尺寸（等宽等高面板） ------------------------
PANEL_H_CM   <- 4.25       # 每个面板高度（与 beta 版一致）
TOP_EXTRA_CM <- 1.0        # 顶部标题留白
WIDTH_CM     <- 8          # 窄幅宽度（与 beta 版一致）

HEIGHT_CM <- n_panels * PANEL_H_CM + TOP_EXTRA_CM
save_fig(combined_plot, name = OUT_BASE, width = WIDTH_CM, height = HEIGHT_CM, units = "cm")

message(sprintf("[DONE] Asp 图完成：面板数=%d，导出尺寸=%.1f x %.1f cm。", n_panels, WIDTH_CM, HEIGHT_CM))
