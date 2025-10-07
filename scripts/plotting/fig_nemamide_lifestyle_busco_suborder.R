#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(scales)
})

# ==== 公共配置 ====
source("src/R/fig_bootstrap.R")  # DIR_PAPER_DATA(), theme_paper(), save_fig()

# ==== 参数 ====
args <- commandArgs(trailingOnly = TRUE)
xlsx_path  <- if (length(args) >= 1 && nzchar(args[1])) args[1] else file.path(DIR_PAPER_DATA(), "Data_assessment.xlsx")
out_base   <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "Fig_2_data_assessment"
sheet_name <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "Nemamide"
if (!file.exists(xlsx_path)) stop("找不到输入文件: ", xlsx_path)

# ==== 配色 ====
pal_suborder <- c(
  Rhabditina = "#D32F2F",
  Spirurina  = "#1976D2",
  Tylenchina = "#388E3C",
  Plectina   = "#db6516ff",
  Others     = "#BDBDBD"
)
pal_lifestyle <- c(
  "Animal-parasitic" = "#ef5350",
  "Plant-parasitic"  = "#8bc34a",
  "Free-living"      = "#42a5f5",
  "Entomopathogenic" = "#ffb300",
  "Others"           = "#bdbdbd"
)
pal_nemamide <- c(Yes = "#4CAF50", No = "#9E9E9E")

# 统一透明度
ALPHA <- 0.35

# ==== 工具函数 ====
na_like <- function(x){
  y <- trimws(as.character(x))
  is.na(x) | y == "" | toupper(y) %in% c("NA","#N/A","N/A")
}
clean_busco <- function(x){
  # 兼容 "99%", "99.5%", "99,5", 99.5, 0.995
  y <- as.character(x)
  y <- stringr::str_replace_all(y, "[,%]", ".")
  y <- stringr::str_replace_all(y, "[^0-9\\.]", "")
  suppressWarnings(num <- as.numeric(y))
  if (all(is.na(num))) return(num)
  if (mean(num <= 1, na.rm = TRUE) > 0.6) num <- num * 100
  num
}
norm_lifestyle <- function(x){
  y <- trimws(as.character(x))
  y[y == ""] <- NA
  y
}
norm_nemamide <- function(x){
  y <- tolower(trimws(as.character(x)))
  y <- ifelse(y %in% c("yes","y","true","1"), "Yes",
       ifelse(y %in% c("no","n","false","0"), "No", NA))
  factor(y, levels = c("Yes","No"))
}

# ==== 读取并清洗 ====
raw <- read_excel(xlsx_path, sheet = sheet_name)
names(raw) <- names(raw) %>%
  stringr::str_replace_all("[^A-Za-z0-9]+", "_") %>%
  stringr::str_replace("^_|_$", "") %>%
  tolower()

col_genus     <- names(raw)[stringr::str_detect(names(raw), "^genus$|^genus_")][1]
col_lifestyle <- names(raw)[stringr::str_detect(names(raw), "lifestyle")][1]
col_suborder  <- names(raw)[stringr::str_detect(names(raw), "suborder")][1]
col_subclass  <- names(raw)[stringr::str_detect(names(raw), "subclass")][1]
col_busco     <- names(raw)[stringr::str_detect(names(raw), "^busco$|busco")][1]
col_nemamide  <- names(raw)[stringr::str_detect(names(raw), "nemamide")][1]
need <- c(col_genus, col_lifestyle, col_suborder, col_subclass, col_busco, col_nemamide)
if (any(is.na(need))) stop("缺少必须列。实际列名：", paste(names(raw), collapse = ", "))

df0 <- raw %>%
  transmute(
    Genus     = .data[[col_genus]],
    Lifestyle = norm_lifestyle(.data[[col_lifestyle]]),
    Suborder  = .data[[col_suborder]],
    Subclass  = .data[[col_subclass]],
    Busco     = clean_busco(.data[[col_busco]]),
    Nemamide  = norm_nemamide(.data[[col_nemamide]])
  ) %>%
  filter(!is.na(Subclass) & Subclass == "Chromadoria")  # 只分析 Chromadoria

# Lifestyle 统一
df0$Lifestyle[is.na(df0$Lifestyle)] <- "Others"
df0$Lifestyle <- factor(df0$Lifestyle,
  levels = c("Animal-parasitic","Plant-parasitic","Free-living","Entomopathogenic","Others"))

# Suborder 统一：仅保留 4 类，其余并入 Others（NA 也归 Others）
keep4 <- c("Rhabditina","Spirurina","Tylenchina","Plectina")
df0$Suborder <- as.character(df0$Suborder)
df0$Suborder[na_like(df0$Suborder) | !(df0$Suborder %in% keep4)] <- "Others"
df0$Suborder <- factor(df0$Suborder, levels = c(keep4, "Others"))

# 丢弃 Nemamide 缺失
df <- df0 %>% filter(!is.na(Nemamide))

# =========================
# 图 A：Lifestyle × Nemamide（数量堆叠 + 段内数量 + 柱顶占比）
# =========================
dfA <- df %>% count(Lifestyle, Nemamide, name = "n")
dfA_sum <- dfA %>%
  group_by(Lifestyle) %>%
  summarise(total = sum(n), yes = sum(n[Nemamide=="Yes"]), .groups="drop") %>%
  mutate(top_label = paste0(round(100*yes/total, 1), "%"))

pA <- ggplot(dfA, aes(x = Lifestyle, y = n, fill = Nemamide)) +
  geom_col(width = 0.7, color = "black", alpha = ALPHA, position = "stack") +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.2) +
  geom_text(data = dfA_sum, aes(x = Lifestyle, y = total, label = top_label),
            vjust = -0.5, inherit.aes = FALSE, size = 3.2) +
  scale_fill_manual(values = pal_nemamide) +
  labs(x = "Lifestyle", y = "Number of genera", fill = "Nemamide") +
  theme_paper() +
  theme(panel.grid = element_blank())

# =========================
# 图 B：BUSCO ~ Nemamide（箱线 + 散点）
# =========================
n_lab_B <- df %>% count(Nemamide, name = "n") %>%
  mutate(label = paste0(as.character(Nemamide), "\n", "n=", n))
lab_vec_B <- setNames(n_lab_B$label, n_lab_B$Nemamide)

pB <- ggplot(df, aes(x = Nemamide, y = Busco, fill = Nemamide)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = ALPHA, color = "black") +
  geom_jitter(width = 0.15, alpha = ALPHA, size = 1.6, color = "grey40") +
  stat_summary(fun = median, geom = "point", size = 2.6, color = "black") +
  scale_fill_manual(values = pal_nemamide, drop = FALSE) +
  scale_x_discrete(labels = lab_vec_B) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 10),
                     labels = function(v) paste0(v, "%")) +
  labs(x = "Nemamide", y = "BUSCO completeness (S%)") +
  theme_paper() +
  theme(panel.grid = element_blank(), legend.position = "none")

# =========================
# 图 C：Suborder × Nemamide（数量堆叠 + 段内数量 + 柱顶占比）
# =========================
dfC <- df %>% count(Suborder, Nemamide, name = "n")
dfC_sum <- dfC %>%
  group_by(Suborder) %>%
  summarise(total = sum(n), yes = sum(n[Nemamide=="Yes"]), .groups="drop") %>%
  mutate(top_label = paste0(round(100*yes/total, 1), "%"))

# 排序（按 Yes 数量降序，tie 用 total）
ordC <- dfC_sum %>% arrange(desc(yes), desc(total)) %>% pull(Suborder) %>% as.character()
dfC$Suborder <- factor(dfC$Suborder, levels = ordC)
dfC_sum$Suborder <- factor(dfC_sum$Suborder, levels = ordC)

pC <- ggplot(dfC, aes(x = Suborder, y = n, fill = Nemamide)) +
  geom_col(width = 0.7, color = "black", alpha = ALPHA, position = "stack") +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.2) +
  geom_text(data = dfC_sum, aes(x = Suborder, y = total, label = top_label),
            vjust = -0.5, inherit.aes = FALSE, size = 3.2) +
  scale_fill_manual(values = pal_nemamide, drop = FALSE) +
  labs(x = "Suborder (Chromadoria)", y = "Number of genera") +
  theme_paper() +
  theme(panel.grid = element_blank())

# =========================
# 图 D：BUSCO ~ Lifestyle（箱线 + 散点）
# =========================
n_lab_D <- df %>% count(Lifestyle, name = "n") %>%
  mutate(label = paste0(as.character(Lifestyle), "\n", "n=", n))
lab_vec_D <- setNames(n_lab_D$label, n_lab_D$Lifestyle)

pD <- ggplot(df, aes(x = Lifestyle, y = Busco, fill = Lifestyle)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = ALPHA, color = "black") +
  geom_jitter(width = 0.18, alpha = ALPHA, size = 1.4, color = "grey40") +
  stat_summary(fun = median, geom = "point", size = 2.4, color = "black") +
  scale_fill_manual(values = pal_lifestyle, drop = FALSE) +
  scale_x_discrete(labels = lab_vec_D) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 10),
                     labels = function(v) paste0(v, "%")) +
  labs(x = "Lifestyle", y = "BUSCO completeness (S%)") +
  theme_paper() +
  theme(panel.grid = element_blank(), legend.position = "none")

# =========================
# 图 E：BUSCO ~ Suborder（箱线 + 散点）
# =========================
df$Suborder <- factor(df$Suborder, levels = ordC)
n_lab_E <- df %>% count(Suborder, name = "n") %>%
  mutate(label = paste0(as.character(Suborder), "\n", "n=", n))
lab_vec_E <- setNames(n_lab_E$label, n_lab_E$Suborder)

pE <- ggplot(df, aes(x = Suborder, y = Busco, fill = Suborder)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = ALPHA, color = "black") +
  geom_jitter(width = 0.18, alpha = ALPHA, size = 1.4, color = "grey40") +
  stat_summary(fun = median, geom = "point", size = 2.4, color = "black") +
  scale_fill_manual(values = pal_suborder, drop = FALSE) +
  scale_x_discrete(labels = lab_vec_E) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 10),
                     labels = function(v) paste0(v, "%")) +
  labs(x = "Suborder (Chromadoria)", y = "BUSCO completeness (S%)") +
  theme_paper() +
  theme(panel.grid = element_blank(), legend.position = "none")

# ==== 保存 ====
save_fig(pA, paste0(out_base, "_lifestyle_count_stack"),  width = 12, height = 11.25, units = "cm")
save_fig(pB, paste0(out_base, "_busco_by_nemamide_box"),  width = 8, height = 10, units = "cm")
save_fig(pC, paste0(out_base, "_suborder_count_stack"),   width = 15, height = 11.25, units = "cm")
save_fig(pD, paste0(out_base, "_busco_by_lifestyle_box"), width = 12, height = 10, units = "cm")
save_fig(pE, paste0(out_base, "_busco_by_suborder_box"),  width = 15, height = 10, units = "cm")
