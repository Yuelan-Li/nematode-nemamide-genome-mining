#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)     # ggplot2::margin
  library(DescTools)   # Cramer's V
  library(igraph)
  library(ggraph)
  library(ggforce)     # 扇形
  library(ggnewscale)  # 第二套 fill 颜色（扇形）
})

## ================= CLI =================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript plot_crosstalk.R <nrps.tsv> <pks.tsv> <out_base> [--pie_by=suborder|lifestyle|none]")
}
nrps_file <- args[1]; pks_file <- args[2]; out_base <- args[3]
get_flag <- function(key, default=NULL) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", key, "="), "", hit[1])
}
pie_by <- tolower(get_flag("pie_by", "suborder"))
if (!pie_by %in% c("suborder","lifestyle","none")) stop("Unknown --pie_by: use suborder|lifestyle|none")

## ================= Framework =================
# 需要: DIR_PAPER_DATA(), DIR_R_FIG(), save_fig(), fig_path(), .build_name()
source("src/R/fig_bootstrap.R")

# Prefer save_fig(); fallback to local SVG/PDF. Avoid double timestamps/extensions.
save_safe <- function(p, out_base, width = 16, height = 12) {
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  used_bootstrap <- FALSE
  if (exists("save_fig", mode = "function")) {
    used_bootstrap <- isTRUE(tryCatch({ save_fig(p, out_base, width=width, height=height); TRUE },
                                     error = function(e) FALSE))
  }
  if (used_bootstrap) { message(">>> Saved via save_fig()"); return(invisible(NULL)) }
  fig_id   <- .build_name(out_base)
  svg_path <- file.path(DIR_R_FIG(), paste0(fig_id, ".svg"))
  pdf_path <- file.path(DIR_R_FIG(), paste0(fig_id, ".pdf"))
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggplot2::ggsave(svg_path, plot=p, width=width, height=height, dpi=300, device=svglite::svglite)
  } else {
    message(">>> svglite not installed; using base::svg fallback.")
    grDevices::svg(svg_path, width=width, height=height); print(p); grDevices::dev.off()
  }
  ggplot2::ggsave(pdf_path, plot=p, width=width, height=height, device="pdf")
  message(">>> Saved (fallback): ", svg_path, " ; ", pdf_path)
}
write_txt <- function(text_vec, name){
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  path <- file.path(DIR_R_FIG(), paste0(.build_name(paste0(out_base, "_", name)), ".txt"))
  writeLines(text_vec, con = path); message(">>> Saved: ", path)
}
write_csv2 <- function(df, name){
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  path <- file.path(DIR_R_FIG(), paste0(.build_name(paste0(out_base, "_", name)), ".csv"))
  readr::write_csv(df, path); message(">>> Saved: ", path)
}

## ================= 1) Read =================
nrps <- readr::read_tsv(nrps_file, show_col_types = FALSE) %>%
  transmute(genus = as.character(Genus),
            suborder = as.character(Suborder),
            lifestyle = as.character(Lifestyle),
            nrps = as.character(Pattern_Status)) %>%
  distinct()

pks  <- readr::read_tsv(pks_file, show_col_types = FALSE) %>%
  transmute(genus = as.character(Genus),
            suborder = as.character(Suborder),
            lifestyle = as.character(Lifestyle),
            pks = as.character(KS_Status)) %>%
  distinct()

common_genus <- intersect(nrps$genus, pks$genus)
if (length(common_genus) == 0) stop("No shared Genus between the two tables.")
nrps <- nrps %>% filter(genus %in% common_genus)
pks  <- pks  %>% filter(genus %in% common_genus)

## ================= 2) Pair within genus + weighting =================
nrps_by <- nrps %>% group_by(genus, suborder, lifestyle) %>%
  summarise(nrps_list = list(sort(unique(nrps))), .groups = "drop")
pks_by  <- pks %>% group_by(genus) %>%
  summarise(pks_list = list(sort(unique(pks))), .groups = "drop")

pairs <- nrps_by %>%
  inner_join(pks_by, by = "genus") %>%
  mutate(n_nrps = lengths(nrps_list),
         n_pks  = lengths(pks_list),
         w_genus = 1/(n_nrps*n_pks),
         combos  = purrr::map2(nrps_list, pks_list, \(a,b) tidyr::expand_grid(nrps=a, pks=b))) %>%
  select(genus, suborder, lifestyle, w_genus, combos) %>%
  tidyr::unnest(combos)
if (nrow(pairs) == 0) stop("No pairable data.")

## ================= 3) Tables =================
tab_raw <- pairs %>% count(pks, nrps, name = "n_raw")
tab_w   <- pairs %>% group_by(pks, nrps) %>% summarise(n_w = sum(w_genus), .groups="drop")
write_csv2(tab_raw, "table_raw_counts")
write_csv2(tab_w,   "table_weighted_by_genus")

## ================= 4) Overall dependence =================
ct_raw <- pairs %>% count(pks, nrps, name="n") %>%
  tidyr::pivot_wider(names_from = nrps, values_from = n, values_fill = 0) %>%
  column_to_rownames("pks") %>% as.matrix()
chisq_raw <- suppressWarnings(chisq.test(ct_raw))
cramv_raw <- DescTools::CramerV(ct_raw, method="bias.corrected")
write_txt(c("=== Contingency (raw counts) ===",
            capture.output(chisq_raw),
            sprintf("Cramer's V (raw) = %.3f", cramv_raw)),
          "03_stats_chisq_cramersV")

## ================= 5) Build network edges/nodes =================
is_lc <- function(x) grepl("(?i)^low[ _-]?confidence$", x)

edges0 <- tab_w %>% filter(n_w > 0) %>%
  filter(!(is_lc(nrps) & is_lc(pks))) %>%  # 去掉 LC<->LC
  rename(weight = n_w)

shorten_label <- function(s) {
  s <- as.character(s)
  s <- gsub("^(?i)NRPS[-_: ]?", "", s, perl = TRUE)
  s <- gsub("^(?i)PKS[-_: ]?",  "", s, perl = TRUE)
  s <- gsub("(?i)^low[ _-]?confidence$", "LC", s)
  s
}

nrps_nodes <- edges0 %>% group_by(nrps) %>% summarise(freq = sum(weight), .groups="drop") %>%
  transmute(id = paste0("NRPS:", nrps),
            label_clean = shorten_label(nrps),
            kind = "NRPS", freq)
pks_nodes  <- edges0 %>% group_by(pks)  %>% summarise(freq = sum(weight), .groups="drop") %>%
  transmute(id = paste0("PKS:",  pks),
            label_clean = shorten_label(pks),
            kind = "PKS",  freq)
nodes <- bind_rows(nrps_nodes, pks_nodes)

edges <- edges0 %>% transmute(from = paste0("NRPS:", nrps),
                              to   = paste0("PKS:",  pks),
                              weight)

used_ids <- unique(c(edges$from, edges$to))
nodes <- nodes %>% filter(id %in% used_ids)

edges_labeled <- edges %>%
  left_join(nodes %>% select(id, label_clean, kind), by = c("from"="id")) %>%
  rename(from_label = label_clean, from_kind = kind) %>%
  left_join(nodes %>% select(id, label_clean, kind), by = c("to"="id")) %>%
  rename(to_label = label_clean, to_kind = kind) %>%
  mutate(fl = tolower(from_label), tl = tolower(to_label))

edges2 <- edges_labeled %>%
  filter(!(fl == "lc" | tl == "lc") | (fl == "lc" & tl == "b") | (tl == "lc" & fl == "b")) %>%
  select(from, to, weight)

freq2 <- edges2 %>%
  pivot_longer(c(from, to), names_to = "end", values_to = "id") %>%
  group_by(id) %>% summarise(freq = sum(weight), .groups = "drop")

nodes2 <- nodes %>%
  semi_join(tibble(id = unique(c(edges2$from, edges2$to))), by = "id") %>%
  select(id, label_clean, kind) %>%
  left_join(freq2, by = "id") %>%
  mutate(freq = ifelse(is.na(freq), 0, freq),
         fill_group = factor(if_else(label_clean == "LC", "LC", kind),
                             levels = c("LC","NRPS","PKS")))

pks_order  <- c("a","b","c","d")
nrps_order <- c("1a","1b","2a","2b","2c","LC")
nodes2 <- nodes2 %>%
  mutate(group = case_when(label_clean == "LC" ~ 3L,
                           kind == "PKS"      ~ 1L,
                           TRUE               ~ 2L),
         rank_in_group = case_when(
           kind == "PKS"  ~ match(label_clean, pks_order),
           kind == "NRPS" ~ match(label_clean, nrps_order),
           TRUE           ~ 99
         ),
         rank_in_group = ifelse(is.na(rank_in_group),
                                100 + rank(label_clean, ties.method="first"),
                                rank_in_group))

g <- graph_from_data_frame(d = edges2, vertices = nodes2, directed = FALSE)
ord <- V(g)$name[order(V(g)$group, V(g)$rank_in_group, decreasing = FALSE)]
g <- igraph::permute(g, match(ord, V(g)$name))

layout_obj <- ggraph::create_layout(g, layout = "linear", circular = TRUE)
layout_obj$x <- layout_obj$x * 0.88
layout_obj$y <- layout_obj$y * 0.88

## ================= 6) 节点扇形组成（权重= w_genus） =================
# 从 pairs 派生每个节点的组成（suborder/lifestyle）
node_mix <- pairs %>%
  select(genus, suborder, lifestyle, w_genus, nrps, pks) %>%
  pivot_longer(c(nrps, pks), names_to = "side", values_to = "state") %>%
  mutate(id = if_else(side == "nrps",
                      paste0("NRPS:", state),
                      paste0("PKS:",  state)))

if (pie_by == "suborder") {
  # 你的 suborder 固定配色
  lev <- c("Plectina","Rhabditina","Spirurina","Tylenchina")
  colors_sub <- c(
    "Plectina"   = "#db6516ff",
    "Rhabditina" = "#D32F2F",
    "Spirurina"  = "#1976D2",
    "Tylenchina" = "#388E3C"
  )
  node_mix <- node_mix %>%
    group_by(id, slice = suborder) %>% summarise(w = sum(w_genus), .groups="drop")
  node_mix$slice <- factor(node_mix$slice, levels = lev)
  pie_palette <- colors_sub
  legend_name <- "Suborder"

} else if (pie_by == "lifestyle") {
  # 你的 lifestyle 固定配色（含复合类）
  lev <- c("Animal-parasitic","Free-living","Plant-parasitic",
           "Entomopathogenic","Free-living/Entomopathogenic")
  colors_ls_fixed <- c(
    "Animal-parasitic"             = "#fdb462",
    "Free-living"                  = "#80ced6",
    "Plant-parasitic"              = "#b3de69",
    "Entomopathogenic"             = "#ffdf80",
    "Free-living/Entomopathogenic" = "#cab2d6"
  )
  node_mix <- node_mix %>%
    group_by(id, slice = lifestyle) %>% summarise(w = sum(w_genus), .groups="drop")
  node_mix$slice <- dplyr::recode(node_mix$slice,
                                  "Free-living / Entomopathogenic"="Free-living/Entomopathogenic",
                                  .default = as.character(node_mix$slice))
  node_mix$slice <- factor(node_mix$slice, levels = lev)
  pie_palette <- colors_ls_fixed
  legend_name <- "Lifestyle"

} else {
  node_mix <- tibble(id=character(), slice=character(), w=double())
}

# 只保留图上存在的节点；归一化到比例并计算起止角
node_mix <- node_mix %>% semi_join(tibble(id = layout_obj$name), by="id")
node_mix <- node_mix %>% group_by(id) %>% mutate(prop = w / sum(w)) %>% ungroup()
if (nrow(node_mix) > 0) {
  node_mix <- node_mix %>%
    arrange(id, slice) %>%
    group_by(id) %>%
    mutate(cum = cumsum(prop),
           start = 2*pi*(lag(cum, default = 0)),
           end   = 2*pi*cum) %>%
    ungroup()
  # 关联坐标并设置半径（随节点频次缩放）
  freq_range <- range(nodes2$freq, na.rm = TRUE)
  scale_r <- function(f) {
    if (diff(freq_range) <= 0) return(0.12)
    0.06 + (f - freq_range[1]) / (diff(freq_range)) * 0.12
  }
  node_xy <- layout_obj %>% as_tibble() %>% select(id=name, x, y) %>%
    left_join(nodes2 %>% select(id, freq), by="id") %>%
    mutate(r_out = vapply(freq, scale_r, numeric(1)),
           r_in  = r_out * 0.55)
  node_mix <- node_mix %>% left_join(node_xy, by="id")
}

## ================= 7) Draw =================
k_strength <- 0.55
set.seed(2024)

p_net <- ggraph(layout_obj) +
  # 边
  ggraph::geom_edge_arc(aes(edge_width = weight, edge_alpha = weight),
                        strength = k_strength, lineend = "round", colour = "black") +
  scale_edge_width(range = c(0.6, 4.8), guide = "none") +
  scale_edge_alpha(range = c(0.18, 0.95), guide = "none") +

  # 节点类型（底色：LC/NRPS/PKS）
  geom_node_point(aes(size = freq, fill = fill_group),
                  shape = 21, colour = "black", stroke = 0.6, alpha = 1) +
  scale_size(range = c(6, 22), guide = "none") +
  scale_fill_manual(
    values = c(LC = "#BDBDBD", NRPS = "#F8766D", PKS = "#00BFC4"),
    name   = "Type", breaks = c("LC","NRPS","PKS"),
    labels = c("Low-confidence","NRPS","PKS")
  ) +

  # 第二套填充：扇形
  ggnewscale::new_scale_fill() +
  { if (pie_by != "none" && nrow(node_mix) > 0)
      ggforce::geom_arc_bar(
        data = node_mix,
        aes(x0 = x, y0 = y, r0 = r_in, r = r_out, start = start, end = end, fill = slice),
        color = NA, alpha = 0.95, inherit.aes = FALSE
      )
    else NULL } +
  { if (pie_by != "none" && nrow(node_mix) > 0)
      scale_fill_manual(values = pie_palette, name = legend_name, drop = TRUE)
    else NULL } +
  # 内圈白盘，保证标签可读
  { if (pie_by != "none" && nrow(node_mix) > 0)
      ggforce::geom_circle(
        data = distinct(node_mix, id, x, y, r_in),
        aes(x0 = x, y0 = y, r = r_in), inherit.aes = FALSE,
        color = NA, fill = "white", alpha = 1
      )
    else NULL } +

  # 标签
  geom_node_text(aes(label = label_clean), size = 3.2, colour = "black") +

  coord_equal(clip = "off") +
  theme_void(base_size = 12) +
  theme(
    legend.position    = "bottom",
    legend.direction   = "horizontal",
    legend.box         = "horizontal",
    legend.box.margin  = ggplot2::margin(t = 16, r = 0, b = 4, l = 0, unit = "pt"),
    legend.margin      = ggplot2::margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
    legend.key.width   = grid::unit(12, "mm"),
    legend.key.height  = grid::unit(5,  "mm"),
    legend.title       = element_blank(),
    legend.text        = element_text(size = 10),
    plot.margin        = grid::unit(c(10, 80, 40, 20), "pt")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE,
                             override.aes = list(size = 6, stroke = .6)))

# 保存
save_safe(p_net, paste0(out_base, "_network_circular_clean"), width = 12, height = 13)
message(">>> DONE. Output at: ", DIR_R_FIG())
