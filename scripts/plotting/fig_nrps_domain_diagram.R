#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggforce)
  library(dplyr)
  library(tidyr)
})

# ==== 公共配置 ====
source("src/R/fig_bootstrap.R")  # 提供：DIR_PAPER_DATA(), theme_paper(), save_fig()

# ========= 配色 =========
col_A_fill   <- "#4DAF4A"
col_TE_fill  <- "#F780BF"
col_C_fill   <- "#FF7F00"
col_PCP_fill <- "#999999"
col_stroke   <- "#000000"

# ========= 几何参数 =========
r_A   <- 0.9
r_C   <- 0.32
r_PCP <- 0.25
r_TE  <- 0.28

offset_C   <- c(x = -1.05, y = +0.35)
offset_PCP <- c(x = +0.65, y = -0.85)
offset_TE  <- c(x = +1.20, y = +0.35)

cell_dx <- 3.0
cell_dy <- 3.0

# ========= 数据：A 标签与排布 =========
A_labels <- c(
  "A1","A1","A1",
  "A4","A4","A3",
  "A4","A4","A4",
  "A4","A4","A4"
)
ncol <- 3
n    <- length(A_labels)
nrow <- ceiling(n / ncol)
show_TE_vec <- rep(TRUE, n)   # 默认每格都有 TE

grid <- tibble::tibble(
  idx = seq_len(n),
  col = ((idx - 1) %% ncol) + 1,
  row = nrow - ((idx - 1) %/% ncol),
  x0  = (col - 1) * cell_dx,
  y0  = (row - 1) * cell_dy,
  A_lab   = A_labels,
  show_TE = show_TE_vec
)

# ========= 圆数据 =========
A_df <- grid %>% transmute(
  x = x0, y = y0, r = r_A, fill = col_A_fill, color = col_stroke, type = "A", lab = A_lab
)
C_df <- grid %>% transmute(
  x = x0 + offset_C["x"], y = y0 + offset_C["y"], r = r_C,
  fill = col_C_fill, color = col_stroke, type = "C"
)
PCP_df <- grid %>% transmute(
  x = x0 + offset_PCP["x"], y = y0 + offset_PCP["y"], r = r_PCP,
  fill = col_PCP_fill, color = col_stroke, type = "PCP"
)
TE_df <- grid %>% filter(show_TE) %>% transmute(
  x = x0 + offset_TE["x"], y = y0 + offset_TE["y"], r = r_TE,
  fill = col_TE_fill, color = col_stroke, type = "TE"
)
A_text <- grid %>% transmute(x = x0, y = y0, lab = A_lab)

# ========= 绘图 =========
p <- ggplot() +
  ggforce::geom_circle(data = C_df,  aes(x0 = x, y0 = y, r = r),
                       fill = C_df$fill, color = C_df$color, linewidth = 0.6) +
  ggforce::geom_circle(data = TE_df, aes(x0 = x, y0 = y, r = r),
                       fill = TE_df$fill, color = TE_df$color, linewidth = 0.6) +
  ggforce::geom_circle(data = PCP_df,aes(x0 = x, y0 = y, r = r),
                       fill = PCP_df$fill,color = PCP_df$color,linewidth = 0.6) +
  ggforce::geom_circle(data = A_df,  aes(x0 = x, y0 = y, r = r),
                       fill = A_df$fill, color = A_df$color, linewidth = 1.1) +
  geom_text(data = A_text, aes(x = x, y = y, label = lab),
            fontface = "bold", size = 5) +
  coord_equal() +
  (if (exists("theme_paper")) theme_paper() else theme_void()) +
  theme(plot.margin = margin(10, 10, 10, 10))

# ========= 输出 =========
out_base <- "fig_A_modules_grid"
width_cm  <- ncol * 3.8
height_cm <- nrow * 3.8

if (exists("save_fig")) {
  save_fig(out_base, p, width_cm = width_cm, height_cm = height_cm)
} else {
  outdir <- "/wormg/4_maker/plot/"
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  ggsave(file.path(outdir, paste0(out_base, ".svg")), p,
         width = width_cm, height = height_cm, units = "cm")
  ggsave(file.path(outdir, paste0(out_base, ".png")), p,
         width = width_cm, height = height_cm, units = "cm", dpi = 300)
}
