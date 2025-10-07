#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggseqlogo)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(dplyr)
})

# ===== 可选：统一路径/保存工具 =====
.have_bootstrap <- FALSE
if (file.exists("src/R/fig_bootstrap.R")) {
  source("src/R/fig_bootstrap.R")
  .have_bootstrap <- TRUE
}

# ===== CLI =====
# 用法：
# Rscript fig_weblogo.R <input_csv> <figure_name> [out_dir] [ncol] [bg] [panel_w_or_per_site_cm] [row_h_cm] [method]
# 说明：
#  - 第6参 ≤ 5 视为“每位点宽(cm)”；否则视为“固定面板宽(cm)”
#  - method: prob | bits  （可出现在第5位及以后任意位置；最后一次出现生效）
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript fig_weblogo.R <input_csv> <figure_name> [out_dir] [ncol] [bg] [panel_w_or_per_site_cm] [row_h_cm] [method]")
}
input_file   <- args[1]
fig_name     <- args[2]
out_dir_arg  <- ifelse(length(args) >= 3, args[3], NA)
ncol_arg     <- ifelse(length(args) >= 4, args[4], NA)
arg5         <- ifelse(length(args) >= 5, args[5], NA)
panelw_arg   <- ifelse(length(args) >= 6, args[6], NA)
rowh_arg     <- ifelse(length(args) >= 7, args[7], NA)

# 扫 method
method_candidates <- c("prob","bits")
method_found <- NA
if (length(args) >= 5) {
  tail_slice <- args[5:length(args)]
  hits <- tail_slice[tail_slice %in% method_candidates]
  if (length(hits) > 0) method_found <- hits[length(hits)]
}
method_arg <- ifelse(is.na(method_found), "prob", method_found)

# bg：仅当第5位不是 method 时才把第5位当 bg
bg_arg <- if (!is.na(arg5) && !(arg5 %in% method_candidates)) arg5 else NA

# ===== 输出目录 =====
default_out_dir <- if (.have_bootstrap && exists("DIR_R_FIG")) DIR_R_FIG() else getwd()
out_dir <- if (is.na(out_dir_arg) || out_dir_arg == "" || out_dir_arg == ".") default_out_dir else out_dir_arg
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ===== 布局参数 =====
ncol_plot <- suppressWarnings(as.integer(ncol_arg)); if (is.na(ncol_plot) || ncol_plot <= 0) ncol_plot <- 1
bg_color  <- ifelse(is.na(bg_arg) || bg_arg == "" || bg_arg == ".", "white", bg_arg)
row_h_cm  <- suppressWarnings(as.numeric(rowh_arg)); if (is.na(row_h_cm) || row_h_cm <= 0) row_h_cm <- 6

# ===== 读数据，Label -> Group（若已有 Group 则不动） =====
df <- read_csv(input_file, col_names = TRUE, show_col_types = FALSE)
if (!("Group" %in% names(df)) && "Label" %in% names(df)) {
  colnames(df)[colnames(df) == "Label"] <- "Group"
}
if (!("Group" %in% names(df))) stop("Input CSV must contain 'Group' (or a 'Label' column to rename).")

# ===== 自动识别位点列（列名为纯数字），并按数字排序 =====
meta_cols <- c("Full_ID","Species","Genus","Group","Label","A_type","Pattern","Pattern_cls")
site_cols_all <- setdiff(names(df), meta_cols)
site_cols_num <- site_cols_all[grepl("^[0-9]+$", site_cols_all)]
if (length(site_cols_num) < 2) stop("No numeric-named site columns found.")
site_cols_ord <- as.character(sort(as.integer(site_cols_num)))
n_sites <- length(site_cols_ord)
message(sprintf("Detected %d site columns: %s%s",
                n_sites, paste(head(site_cols_ord, 12), collapse=","), if (n_sites>12) ", ..."))

# ===== 拼接序列（长度 = n_sites）=====
df <- df %>%
  mutate(across(all_of(site_cols_ord), ~ toupper(as.character(.)))) %>%
  mutate(Seq = apply(dplyr::across(all_of(site_cols_ord)), 1, paste0, collapse = ""))

before_n <- nrow(df)
df <- df %>% filter(!is.na(Seq) & nchar(Seq) == n_sites)
after_n  <- nrow(df)
message(sprintf("Valid sequences: %d / %d (len=%d)", after_n, before_n, n_sites))
if (after_n == 0) stop("No valid sequences after filtering.")

# ===== 分组聚合（保持 Group 序）=====
grouped_seqs <- df %>% group_by(Group) %>% summarise(Seqs = list(Seq), .groups = "drop")
if (is.factor(df$Group)) {
  grouped_seqs <- grouped_seqs %>% mutate(.ord = match(Group, levels(df$Group))) %>% arrange(.ord) %>% select(-.ord)
} else {
  grouped_seqs <- grouped_seqs %>% arrange(Group)
}

# ===== 面板宽：每位点宽 或 固定宽 =====
panelw_raw <- suppressWarnings(as.numeric(panelw_arg))
per_site_cm_default <- 0.6
if (is.na(panelw_raw)) {
  per_site_cm <- per_site_cm_default
  panel_w_cm  <- per_site_cm * n_sites
} else if (panelw_raw <= 5) {
  per_site_cm <- panelw_raw
  panel_w_cm  <- per_site_cm * n_sites
} else {
  per_site_cm <- NA_real_
  panel_w_cm  <- panelw_raw
}

# ===== 逐组绘图（x 轴 = 真实位点号）=====
breaks_x <- seq_len(n_sites)
labels_x <- site_cols_ord

plot_list <- list()
for (i in seq_len(nrow(grouped_seqs))) {
  group_name <- grouped_seqs$Group[i]
  seqs <- grouped_seqs$Seqs[[i]]
  message(sprintf("Group: %-30s | Seqs: %4d", group_name, length(seqs)))
  if (length(seqs) == 0) next

  p <- ggseqlogo(seqs, method = method_arg, seq_type = "aa")
  # 避免 "Scale for x is already present" 的噪音提示
  p <- suppressWarnings(
    p + scale_x_continuous(breaks = breaks_x, labels = labels_x, expand = expansion(mult = c(0.01, 0.01)))
  )
  p <- p +
    ggtitle(group_name) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title    = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = "none",
      panel.grid    = element_blank(),
      axis.title.x  = element_blank(),
      axis.title.y  = element_blank()
    )

  # x 轴刻度竖放（始终生效）
p <- p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

  plot_list[[length(plot_list) + 1]] <- p
}
if (length(plot_list) == 0) stop("No non-empty groups to plot.")

# ===== 拼版 + 背景 =====
final_plot <- wrap_plots(plotlist = plot_list, ncol = ncol_plot, guides = "collect")
final_plot <- final_plot & theme(
  plot.background  = element_rect(fill = bg_color, colour = NA),
  panel.background = element_rect(fill = bg_color, colour = NA)
)

# ===== 尺寸 =====
n_groups   <- length(plot_list)
n_rows     <- max(1, ceiling(n_groups / ncol_plot))
total_w_cm <- panel_w_cm * ncol_plot
total_h_cm <- row_h_cm   * n_rows

if (is.na(per_site_cm)) {
  msg_wmode <- sprintf("fixed_panel=%.2fcm", panel_w_cm)
} else {
  msg_wmode <- sprintf("per_site=%.2fcm -> panel_w=%.2fcm", per_site_cm, panel_w_cm)
}
message(sprintf("Layout: ncol=%d, nrow=%d ; %s ; total_w=%.2fcm, total_h=%.2fcm ; method=%s ; bg=%s",
                ncol_plot, n_rows, msg_wmode, total_w_cm, total_h_cm, method_arg, bg_color))

# ===== 保存 =====
out_file_svg <- if (.have_bootstrap && exists("fig_path")) {
  fig_path(fig_name, ext = "svg")
} else {
  file.path(out_dir, paste0(fig_name, ".svg"))
}

out_file_pdf <- if (.have_bootstrap && exists("fig_path")) {
  fig_path(fig_name, ext = "pdf")
} else {
  file.path(out_dir, paste0(fig_name, ".pdf"))
}

if (.have_bootstrap && exists("save_fig")) {
  sf <- get("save_fig"); sf_args <- names(formals(sf))
  call_list <- list(final_plot, fig_name)
  if ("width" %in% sf_args)  call_list$width  <- total_w_cm
  if ("height" %in% sf_args) call_list$height <- total_h_cm
  if ("units" %in% sf_args)  call_list$units  <- "cm"
  if ("bg" %in% sf_args)     call_list$bg     <- bg_color
  if ("exts" %in% sf_args)   call_list$exts   <- c("svg","pdf")   # 改这里：同时保存svg和pdf
  do.call(sf, call_list)
  message(sprintf("Saved via save_fig(): %s, %s", out_file_svg, out_file_pdf))
} else {
  # svg
  ggsave(filename = out_file_svg, plot = final_plot,
         width = total_w_cm, height = total_h_cm,
         units = "cm", device = "svg", bg = bg_color)
  message(sprintf("Saved via ggsave(): %s", out_file_svg))
  # pdf
  ggsave(filename = out_file_pdf, plot = final_plot,
         width = total_w_cm, height = total_h_cm,
         units = "cm", device = "pdf", bg = bg_color)
  message(sprintf("Saved via ggsave(): %s", out_file_pdf))
}