#!/usr/bin/env Rscript
# ==== UV spectra overlay (labels drive colors) ====
# - source src/R/fig_bootstrap.R
# - CLI: <out_base> <file1=Label1> [file2=Label2 ...]
# - bare filenames -> DIR_PAPER_DATA()
# - legend order = input label order
# - export via save_fig() (units="cm", exts from config)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})
source("src/R/fig_bootstrap.R")  # DIR_*(), theme_paper(), save_fig()

# -------- Args --------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("用法: Rscript scripts/plotting/fig_plot_uv.R <out_base> <file1=Label1> [file2=Label2 ...]")
}
OUT_BASENAME <- args[1]
pairs <- args[-1]

FILES_IN <- sub("=.*$", "", pairs)
LABELS   <- sub("^[^=]*=", "", pairs)
if (any(FILES_IN == "" | LABELS == "")) stop("[ERROR] 参数必须是 file=Label 形式。")

# -------- Paths --------
resolve_path <- function(f) {
  if (grepl("/", f)) {
    if (file.exists(f)) return(f)
    f2 <- DIR_PAPER_DATA(f)
    if (file.exists(f2)) return(f2)
    stop(sprintf("[ERROR] 文件不存在: %s（也尝试：%s）", f, f2))
  }
  f_pd <- DIR_PAPER_DATA(f)
  if (file.exists(f_pd)) return(f_pd)
  if (file.exists(f)) return(f)
  stop(sprintf("[ERROR] 文件不存在: %s（尝试于 %s 与当前目录）", f, DIR_PAPER_DATA()))
}

# -------- IO --------
read_one <- function(f_in, lab) {
  f <- resolve_path(f_in)
  df <- tryCatch(read.delim(f, header = FALSE, stringsAsFactors = FALSE),
                 error = function(e) stop(sprintf("[ERROR] 读取失败 %s -> %s", f, e$message)))
  if (ncol(df) < 2) stop(sprintf("[ERROR] 文件列数不足(需>=2列): %s", f))
  df <- df[, 1:2, drop = FALSE]
  colnames(df) <- c("wavelength", "absorbance")
  df$wavelength <- suppressWarnings(as.numeric(df$wavelength))
  df$absorbance <- suppressWarnings(as.numeric(df$absorbance))
  n0 <- nrow(df)
  df <- df %>% filter(!is.na(wavelength), !is.na(absorbance))
  if (nrow(df) == 0) stop(sprintf("[ERROR] 文件无有效数值数据: %s", f))
  if (nrow(df) < n0) message(sprintf("[WARN] %s: 移除了 %d 行非数值/缺失。", f, n0 - nrow(df)))
  df$sample <- lab
  df
}

uv_list <- mapply(read_one, FILES_IN, LABELS, SIMPLIFY = FALSE)
uv_df <- dplyr::bind_rows(uv_list) %>%
  dplyr::filter(wavelength >= 220, wavelength <= 400)
if (nrow(uv_df) == 0) stop("[ERROR] 过滤到 220–400 nm 后无数据。")

# -------- Order & Palette --------
order_used <- intersect(unique(LABELS), unique(uv_df$sample))
base_colors <- c("#160ee8ff", "#e71313ff", "#03de27ff")
if (length(order_used) > length(base_colors)) {
  message(sprintf("[WARN] 样本数 > 3，将循环使用颜色。n=%d", length(order_used)))
}
pal_used <- setNames(base_colors[(seq_along(order_used) - 1) %% length(base_colors) + 1],
                     order_used)
uv_df$sample <- factor(uv_df$sample, levels = order_used, ordered = TRUE)

# -------- Plot --------
y_max <- max(uv_df$absorbance, na.rm = TRUE)
if (!is.finite(y_max) || y_max <= 0) stop("[ERROR] 最大吸光度不合理。")
y_lim <- c(0, y_max * 1.1)

p <- ggplot(uv_df, aes(x = wavelength, y = absorbance, color = sample)) +
  geom_line(linewidth = 0.4) +
  # 关键修改1：给右侧留出 2% 的内部 padding，避免 400 贴边被裁
  scale_x_continuous(limits = c(220, 400),
                     breaks = seq(220, 400, 60),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(limits = y_lim, expand = c(0, 0)) +
  scale_color_manual(values = pal_used, breaks = order_used, name = NULL) +
  labs(x = "Wavelength (nm)", y = NULL) +
  theme_paper() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    axis.title.x = element_text(size = 11),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = c(0.78, 0.83),
    legend.background = element_blank(),
    plot.title = element_blank(),
    # 关键修改2：增大右侧绘图外边距，防止导出裁切掉刻度文字
    plot.margin = margin(5.5, 12, 5.5, 5.5, unit = "pt")
  )

# -------- Export --------
save_fig(p, name = OUT_BASENAME, width = 8, height = 8, units = "cm")
message("[DONE] UV 图完成。")
