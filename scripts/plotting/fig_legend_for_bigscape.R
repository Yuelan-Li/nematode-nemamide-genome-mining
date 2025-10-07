#!/usr/bin/env Rscript
# fig_legend_for_bigscape.R
# 直接绘制“点+文本”的单列伪图例，避免 get_legend() 在某些保存流程中被清空

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

# ============== 兼容你的框架 ==============
if (file.exists("src/R/fig_bootstrap.R")) {
  source("src/R/fig_bootstrap.R")  # 应该提供 DIR_R_FIG(), save_fig(), ...
}

# ============== CLI ==============
# 用法：
#   Rscript fig_legend_for_bigscape.R <out_base> [--point_size=6] [--text_size=10] [--row_gap=0.9]
argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) < 1) stop("Usage: Rscript fig_legend_for_bigscape.R <out_base> [--point_size=6] [--text_size=10] [--row_gap=0.9]")
out_base <- argv[1]
get_flag <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), argv, value = TRUE)
  if (length(hit) == 0) return(default)
  val <- sub(paste0("^--", key, "="), "", hit[1])
  vn <- suppressWarnings(as.numeric(val))
  if (!is.na(vn)) vn else val
}
pt_size  <- get_flag("point_size", 6)
txt_size <- get_flag("text_size", 10)
row_gap  <- get_flag("row_gap", 0.9)   # 行距（越小越紧凑）

# ============== 颜色与顺序（严格按你给的） ==============
cols <- c(
  "PKS-a_NRPS-1a" = "#f781bf",
  "PKS-a_NRPS-2a" = "#ff7f00",
  "PKS-a_NRPS-2b" = "#4daf4a",
  "PKS-a_NRPS-2c" = "#e41a1c",
  "PKS-c_NRPS-1a" = "#AF2239",
  "PKS-c_NRPS-1b" = "#377eb8",
  "PKS-c_NRPS-2a" = "#984ea3",
  "PKS-d_NRPS-1b" = "#a65628",
  "Low-confidence" = "#969696"
)

labels <- names(cols)
n <- length(labels)

# 构造“纵向排列”的坐标：y 从 n 到 1，保证导出时按给定顺序自上而下
df <- tibble::tibble(
  label = factor(labels, levels = labels),
  fill  = unname(cols),
  y     = rev(seq_len(n)),
  x_pt  = 0,      # 点的 x
  x_tx  = 0.7     # 文本的 x（与点水平间距）
)

# ============== 画面（点 + 文本） ==============
p <- ggplot(df) +
  geom_point(aes(x = x_pt, y = y),
             shape = 21, fill = df$fill, color = "black",
             stroke = 0.6, size = pt_size) +
  geom_text(aes(x = x_tx, y = y, label = label),
            hjust = 0, size = txt_size / .pt) +  # .pt: ggplot2 点数到毫米的换算常量
  coord_cartesian(xlim = c(-0.2, 6)) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  theme_void(base_size = txt_size) +
  theme(
    plot.margin = ggplot2::margin(8, 8, 8, 8),
    # 行距：通过缩放 y 轴 breaks 的间隔感（简单法：整体压缩 y 值）
    # 我们用 coord_cartesian + expand 控制上下间距，row_gap 提供用户控制密度
    # 若要更紧凑，可传 --row_gap=0.8 或更小
  )

# 可选：根据 row_gap 缩放画布高度（经验：每条约 0.45 高度 cm）
unit_h <- 0.45 * row_gap
fig_h  <- max(3.0, n * unit_h)  # 最低给 3cm，避免太小
fig_w  <- 6.0 * 0.6             # 单列，宽 3.6cm 比较合适
# ============== 保存 ==============
save_safe <- function(plot_obj, out_base, width = fig_w, height = fig_h, dpi = 300) {
  if (exists("save_fig", mode = "function")) {
    save_fig(plot_obj, out_base, width = width, height = height)
    cat(">>> Saved via save_fig(): ", out_base, "\n", sep = "")
  } else {
    out_dir <- file.path("paper", "R_figure")
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    png_path <- file.path(out_dir, paste0(out_base, ".png"))
    svg_path <- file.path(out_dir, paste0(out_base, ".svg"))
    pdf_path <- file.path(out_dir, paste0(out_base, ".pdf"))
    ggsave(png_path, plot_obj, width = width, height = height, dpi = dpi, bg = "white")
    ggsave(svg_path, plot_obj, width = width, height = height, bg = "white")
    ggsave(pdf_path, plot_obj, width = width, height = height, bg = "white")
    cat("Saved: ", png_path, "\nSaved: ", svg_path, "\nSaved: ", pdf_path, "\n", sep = "")
  }
}
save_safe(p, out_base)
