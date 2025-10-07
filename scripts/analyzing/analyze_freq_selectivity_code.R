#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
})

# ---------- 工具函数 ----------
.getcol_chr <- function(d, nm) {           # 安全取列：不存在则 NA（字符）
  if (nm %in% names(d)) as.character(d[[nm]]) else rep(NA_character_, nrow(d))
}
.norm_site_vec <- function(x) {            # 位点字符标准化：NA -> '-'；大写
  y <- as.character(x); y[is.na(y)] <- "-"; toupper(y)
}
.adj_to_one_4dp <- function(freq) {        # Prop 四舍五入4位，组内和==1（误差给最大项）
  raw <- freq / sum(freq)
  r4  <- round(raw, 4)
  diff <- round(1 - sum(r4), 4)
  if (length(r4) > 0) {
    idx <- which.max(raw)
    r4[idx] <- r4[idx] + diff
  }
  r4 <- round(r4, 4)
  r4[abs(r4) < 5e-05] <- 0
  r4
}

# ---------- CLI ----------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript analyze_freq_selectivity_code.R <input_csv> <fig_name> <out_dir>")
input_csv <- args[[1]]; fig_name <- args[[2]]; out_dir <- args[[3]]
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 固定10个位点列（顺序严格）
site_fixed <- c("235","236","239","278","299","301","322","330","331","517")

# ---------- 读数据 ----------
d0 <- read_csv(input_csv, col_names = TRUE, show_col_types = FALSE)
if (ncol(d0) < 15) stop("CSV 至少需要 15 列（第4=Label，第15=Pattern）。")
col_label   <- names(d0)[4]
col_pattern <- names(d0)[15]

# 全部数字位点列（用于有效性筛选）
meta_cols <- c("Full_ID","Species","Genus","Group","Label","A_type","Pattern","Pattern_cls")
site_all  <- setdiff(names(d0), meta_cols)
site_all  <- site_all[grepl("^[0-9]+$", site_all)]
if (length(site_all) < 2) stop("未找到 ≥2 个数字命名的位点列。")
site_all  <- as.character(sort(as.integer(site_all)))

# ---------- 有效性筛选 ----------
d1 <- d0 %>%
  mutate(across(all_of(site_all), ~ toupper(as.character(.)))) %>%
  mutate(Seq = apply(dplyr::across(all_of(site_all)), 1, paste0, collapse = ""))
valid <- !is.na(d1$Seq) & nchar(d1$Seq) == length(site_all)
message(sprintf("[OneShot] 有效行：%d / %d（位点列总数=%d）", sum(valid), nrow(d1), length(site_all)))
if (!any(valid)) stop("没有可用于导出的有效行。")
d1 <- d1[valid, , drop = FALSE]

# 缺的 site_fixed 列提示并补 NA
missing_sites <- setdiff(site_fixed, names(d1))
if (length(missing_sites) > 0) {
  message("[OneShot] 警告：缺失位点列 -> ", paste(missing_sites, collapse = ","))
  for (cc in missing_sites) d1[[cc]] <- NA
}

# ---------- 1) 行级明细（现在含 Code10） ----------
rows_tbl <- tibble(
  Label   = .getcol_chr(d1, col_label),
  Pattern = .getcol_chr(d1, col_pattern),
  Full_ID = .getcol_chr(d1, "Full_ID"),
  Species = .getcol_chr(d1, "Species"),
  Genus   = .getcol_chr(d1, "Genus")
)
site_tbl <- map_dfc(site_fixed, ~ tibble(!!.x := .getcol_chr(d1, .x)))
rows_tbl <- bind_cols(rows_tbl, site_tbl)

# 新增：Code10（按固定10个位点拼接；NA->'-'；大写），并把列顺序定为 Genus 后接 Code10
code_mat_rows <- map_dfc(site_fixed, ~ .norm_site_vec(.getcol_chr(rows_tbl, .x)))
rows_tbl <- rows_tbl %>%
  mutate(Code10 = apply(as.matrix(code_mat_rows), 1, paste0, collapse = "")) %>%
  dplyr::select(Label, Pattern, Full_ID, Species, Genus, Code10, dplyr::all_of(site_fixed))

# ---------- 2) 联合频次（Label×Pattern） long ----------
joint_long <- rows_tbl %>% count(Label, Pattern, name = "Freq") %>% arrange(desc(Freq), Label, Pattern)

# ---------- 3) 联合频次 crosstab ----------
joint_crosstab <- joint_long %>% pivot_wider(names_from = Pattern, values_from = Freq, values_fill = 0) %>% arrange(Label)

# ---------- 4) 汇总：按 Label / 按 Pattern ----------
sum_by_label   <- joint_long %>% group_by(Label)   %>% summarise(Total = sum(Freq), .groups = "drop") %>% arrange(desc(Total), Label)
sum_by_pattern <- joint_long %>% group_by(Pattern) %>% summarise(Total = sum(Freq), .groups = "drop") %>% arrange(desc(Total), Pattern)

# ---------- 5) Code10（Label×Pattern 级别） ----------
code_mat <- map_dfc(site_fixed, ~ .norm_site_vec(.getcol_chr(d1, .x)))
code10   <- apply(as.matrix(code_mat), 1, paste0, collapse = "")
code10_tbl <- tibble(
  Label   = .getcol_chr(d1, col_label),
  Pattern = .getcol_chr(d1, col_pattern),
  Code10  = code10
)

code10_lp_long <- code10_tbl %>%                               # Label×Pattern×Code10
  count(Label, Pattern, Code10, name = "Freq") %>%
  group_by(Label, Pattern) %>%
  mutate(Total = sum(Freq),
         Prop  = .adj_to_one_4dp(Freq)) %>%
  arrange(desc(Freq), Code10, .by_group = TRUE) %>%
  mutate(Rank = row_number(),
         Prop_4dp = sprintf("%.4f", Prop)) %>%
  ungroup()

code10_lp_summary <- code10_lp_long %>% filter(Rank == 1) %>% arrange(Label, Pattern)

# ---------- 6) Code10（仅按 Label 聚合，忽略 Pattern） ----------
code10_l_long <- code10_tbl %>%                                # Label×Code10
  count(Label, Code10, name = "Freq") %>%
  group_by(Label) %>%
  mutate(Total = sum(Freq),
         Prop  = .adj_to_one_4dp(Freq)) %>%
  arrange(desc(Freq), Code10, .by_group = TRUE) %>%
  mutate(Rank = row_number(),
         Prop_4dp = sprintf("%.4f", Prop)) %>%
  ungroup()

code10_l_summary <- code10_l_long %>% filter(Rank == 1) %>% arrange(Label)

# ---------- 写出 ----------
outfile_rows        <- file.path(out_dir, paste0(fig_name, "_rows_Label(4)+Pattern(15)_with_sites.tsv"))
outfile_joint_l     <- file.path(out_dir, paste0(fig_name, "_joint_Label(4)+Pattern(15)_long.csv"))
outfile_joint_w     <- file.path(out_dir, paste0(fig_name, "_joint_Label(4)+Pattern(15)_crosstab.csv"))
outfile_sum_L       <- file.path(out_dir, paste0(fig_name, "_Label(4)_sum.csv"))
outfile_sum_P       <- file.path(out_dir, paste0(fig_name, "_Pattern(15)_sum.csv"))
outfile_code10_lp_l <- file.path(out_dir, paste0(fig_name, "_joint_Label(4)+Pattern(15)+Code10_long.csv"))
outfile_code10_lp_s <- file.path(out_dir, paste0(fig_name, "_joint_Label(4)+Pattern(15)+Code10_summary.csv"))
outfile_code10_l_l  <- file.path(out_dir, paste0(fig_name, "_joint_Label(4)+Code10_long.csv"))
outfile_code10_l_s  <- file.path(out_dir, paste0(fig_name, "_joint_Label(4)+Code10_summary.csv"))

write_tsv(rows_tbl, outfile_rows, na = "NA")
write_csv(joint_long,     outfile_joint_l)
write_csv(joint_crosstab, outfile_joint_w)
write_csv(sum_by_label,   outfile_sum_L)
write_csv(sum_by_pattern, outfile_sum_P)
write_csv(code10_lp_long  %>% select(Label, Pattern, Code10, Freq, Total, Prop, Prop_4dp, Rank), outfile_code10_lp_l)
write_csv(code10_lp_summary %>% select(Label, Pattern, Code10, Freq, Total, Prop, Prop_4dp, Rank), outfile_code10_lp_s)
write_csv(code10_l_long   %>% select(Label, Code10, Freq, Total, Prop, Prop_4dp, Rank), outfile_code10_l_l)
write_csv(code10_l_summary%>% select(Label, Code10, Freq, Total, Prop, Prop_4dp, Rank), outfile_code10_l_s)

message(
  "[OneShot] 写出：\n- ", outfile_rows,
  "\n- ", outfile_joint_l,
  "\n- ", outfile_joint_w,
  "\n- ", outfile_sum_L,
  "\n- ", outfile_sum_P,
  "\n- ", outfile_code10_lp_l,
  "\n- ", outfile_code10_lp_s,
  "\n- ", outfile_code10_l_l,
  "\n- ", outfile_code10_l_s
)
