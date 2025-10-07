#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(scales)
})

# ========= 公共配置 =========
source("src/R/fig_bootstrap.R")  # DIR_PAPER_DATA(), theme_paper(), save_fig()

# ========= 参数 =========
args <- commandArgs(trailingOnly = TRUE)
xlsx_path  <- if (length(args) >= 1 && nzchar(args[1])) args[1] else file.path(DIR_PAPER_DATA(), "Data_assessment.xlsx")
out_base   <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "Fig_2_data_assessment"
sheet_name <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "Nemamide"
if (!file.exists(xlsx_path)) stop("找不到输入文件: ", xlsx_path)

# ========= 配色 =========
pal_lifestyle <- c(
  "Animal-parasitic" = "#ef5350",
  "Plant-parasitic"  = "#8bc34a",
  "Free-living"      = "#42a5f5",
  "Entomopathogenic" = "#ffb300",
  "Others"           = "#bdbdbd"
)
ALPHA <- 0.35

# ========= 小工具 =========
na_like <- function(x){
  y <- trimws(as.character(x))
  is.na(x) | y == "" | toupper(y) %in% c("NA","#N/A","N/A")
}
clean_busco <- function(x){
  y <- as.character(x)
  y <- stringr::str_replace_all(y, "[,%]", ".")
  y <- stringr::str_replace_all(y, "[^0-9\\.]", "")
  suppressWarnings(as.numeric(y))
}

norm_lifestyle <- function(x){
  y <- trimws(as.character(x)); y[y==""] <- NA; y
}
norm_nemamide <- function(x){
  y <- tolower(trimws(as.character(x)))
  y <- ifelse(y %in% c("yes","y","true","1"), "Yes",
       ifelse(y %in% c("no","n","false","0"), "No", NA))
  factor(y, levels = c("Yes","No"))
}

# ========= 读取与清洗 =========
raw <- read_excel(xlsx_path, sheet = sheet_name)
names(raw) <- names(raw) |>
  stringr::str_replace_all("[^A-Za-z0-9]+", "_") |>
  stringr::str_replace("^_|_$", "") |>
  tolower()

col_genus     <- names(raw)[stringr::str_detect(names(raw), "^genus$|^genus_")][1]
col_lifestyle <- names(raw)[stringr::str_detect(names(raw), "lifestyle")][1]
col_subclass  <- names(raw)[stringr::str_detect(names(raw), "subclass")][1]
col_nemamide  <- names(raw)[stringr::str_detect(names(raw), "nemamide")][1]
need <- c(col_genus, col_lifestyle, col_subclass, col_nemamide)
if (any(is.na(need))) stop("缺少必须列：", paste(names(raw), collapse = ", "))

df <- raw |>
  transmute(
    Genus     = .data[[col_genus]],
    Lifestyle = norm_lifestyle(.data[[col_lifestyle]]),
    Subclass  = .data[[col_subclass]],
    Nemamide  = norm_nemamide(.data[[col_nemamide]])
  ) |>
  filter(!is.na(Subclass) & Subclass == "Chromadoria") |>
  mutate(Lifestyle = replace_na(Lifestyle, "Others"),
         Lifestyle = factor(Lifestyle,
           levels = c("Animal-parasitic","Plant-parasitic","Free-living","Entomopathogenic","Others"))) |>
  filter(Nemamide == "Yes")  # 只保留含 nemamide 的属

# 汇总：按 Lifestyle 计数与占比
df_cnt <- df |>
  count(Lifestyle, name = "n") |>
  mutate(total = sum(n),
         pct = n / total,
         Lifestyle = fct_reorder(Lifestyle, n, .desc = TRUE))  # 按数量降序

# 绘图
p_yes <- ggplot(df_cnt, aes(x = Lifestyle, y = n, fill = Lifestyle)) +
  geom_col(width = 0.7, color = "black", alpha = ALPHA) +
  geom_text(aes(label = n), vjust = 1.1, color = "black", size = 3.2) +
  geom_text(aes(label = paste0(round(pct * 100, 1), "%"), y = n),
            vjust = -0.5, size = 3.2) +
  scale_fill_manual(values = pal_lifestyle, guide = "none") +
  labs(x = "Lifestyle",
       y = "Number of genera") +
  theme_paper() +
  theme(panel.grid = element_blank())

# 保存
save_fig(p_yes, paste0(out_base, "_lifestyle_yes_only"), width = 10, height = 9.5, units = "cm")
