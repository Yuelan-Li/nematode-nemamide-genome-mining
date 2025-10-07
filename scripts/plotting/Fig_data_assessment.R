#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

# ===== 公共配置 =====
source("src/R/fig_bootstrap.R")   # 提供 DIR_PAPER_DATA(), theme_paper(), save_fig()

# ===== 参数 =====
args <- commandArgs(trailingOnly = TRUE)
xlsx_path  <- if (length(args) >= 1 && nzchar(args[1])) args[1] else file.path(DIR_PAPER_DATA(), "Data_assessment.xlsx")
out_base   <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "fig_busco_by_subclass_box"
sheet_name <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "All_data"
if (!file.exists(xlsx_path)) stop("找不到输入文件: ", xlsx_path)

# ===== 配色（固定三类） =====
pal_subc_3 <- c(
  Dorylaimia  = "#D62728",
  Enoplia     = "#2CA02C",
  Chromadoria = "#1F77B4"
)

# ===== 工具函数 =====
na_like <- function(x){
  y <- trimws(as.character(x))
  is.na(x) | y == "" | toupper(y) %in% c("NA","#N/A","N/A")
}
clean_busco <- function(x){
  # 兼容 "99.5%", "99,5 %", 99.5, 0.995
  y <- as.character(x)
  y <- stringr::str_replace_all(y, "[,%]", ".")
  y <- stringr::str_replace_all(y, "[^0-9\\.]", "")
  suppressWarnings(num <- as.numeric(y))
  if (all(is.na(num))) return(num)
  if (mean(num <= 1, na.rm = TRUE) > 0.6) num <- num * 100
  num
}

# ===== 读与清洗 =====
raw <- read_excel(xlsx_path, sheet = sheet_name)
names(raw) <- names(raw) |>
  stringr::str_replace_all("[^A-Za-z0-9]+", "_") |>
  stringr::str_replace("^_|_$", "") |>
  tolower()

col_subclass <- names(raw)[stringr::str_detect(names(raw), "subclass")][1]
col_busco    <- names(raw)[stringr::str_detect(names(raw), "busco")][1]
if (is.na(col_subclass) || is.na(col_busco)) {
  stop("需要列：subclass / busco*；实际列名：", paste(names(raw), collapse = ", "))
}

df <- raw |>
  transmute(
    subclass = .data[[col_subclass]],
    busco    = clean_busco(.data[[col_busco]])
  ) |>
  mutate(
    subclass = ifelse(na_like(subclass), NA, as.character(subclass))
  ) |>
  filter(subclass %in% c("Chromadoria","Enoplia","Dorylaimia"),
         !is.na(busco))

# 固定顺序：Dorylaimia → Enoplia → Chromadoria
df$subclass <- factor(df$subclass, levels = c("Dorylaimia","Enoplia","Chromadoria"))

# x 轴标签：主标签为 subclass，下一行显示 n
n_lab <- df %>%
  count(subclass, name = "n") %>%
  mutate(label = paste0(as.character(subclass), "\n", "n=", n))
lab_vec <- setNames(n_lab$label, n_lab$subclass)

# ===== 作图：箱线 + 散点 =====
p <- ggplot(df, aes(x = subclass, y = busco, fill = subclass)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.45, color = "black") +
  geom_jitter(width = 0.15, alpha = 0.35, size = 1.5, color = "grey40") +
  stat_summary(fun = median, geom = "point", size = 2.6, color = "black") +
  scale_fill_manual(values = pal_subc_3, drop = FALSE) +
  scale_x_discrete(labels = lab_vec) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 10),
                     labels = function(v) paste0(v, "%")) +
  labs(x = "Subclass", y = "BUSCO completeness (S%)") +
  theme_paper() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none"
  )

# ===== 输出（宽度 10 cm） =====
save_fig(p, out_base, width = 9, height = 10, units = "cm")
