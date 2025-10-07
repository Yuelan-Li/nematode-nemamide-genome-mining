#!/usr/bin/env Rscript 
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)    # 确保有 ggplot2::margin
  library(DescTools)  # Cramer's V
  library(igraph)
  library(ggraph)
})

## ================= CLI =================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript plot_crosstalk.R <nrps.tsv> <pks.tsv> <out_base>")
}
nrps_file <- args[1]; pks_file <- args[2]; out_base <- args[3]

## ================= Framework =================
# Needs: DIR_PAPER_DATA(), DIR_R_FIG(), save_fig(), fig_path(), .build_name()
source("src/R/fig_bootstrap.R")

# Prefer save_fig(); fallback to local SVG/PDF. Avoid double timestamps/extensions.
save_safe <- function(p, out_base, width = 16, height = 12) {
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  used_bootstrap <- FALSE
  if (exists("save_fig", mode = "function")) {
    used_bootstrap <- isTRUE(tryCatch({
      save_fig(p, out_base, width = width, height = height)
      TRUE
    }, error = function(e) FALSE))
  }
  if (used_bootstrap) { message(">>> Saved via save_fig()"); return(invisible(NULL)) }

  fig_id   <- .build_name(out_base)
  svg_path <- file.path(DIR_R_FIG(), paste0(fig_id, ".svg"))
  pdf_path <- file.path(DIR_R_FIG(), paste0(fig_id, ".pdf"))
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggplot2::ggsave(svg_path, plot = p, width = width, height = height,
                    dpi = 300, device = svglite::svglite)
  } else {
    message(">>> svglite not installed; using base::svg fallback.")
    grDevices::svg(svg_path, width = width, height = height); print(p); grDevices::dev.off()
  }
  ggplot2::ggsave(pdf_path, plot = p, width = width, height = height, device = "pdf")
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

## ================= 5) Circular arc network (LC only with 'b'; LC grey; fixed order; NO edge labels) =================
is_lc <- function(x) grepl("(?i)^low[ _-]?confidence$", x)

# Keep everything except LC <-> LC
edges0 <- tab_w %>%
  filter(n_w > 0) %>%
  filter(!(is_lc(nrps) & is_lc(pks))) %>%
  rename(weight = n_w)

# Shorten labels & strip "NRPS"/"PKS" (Low-confidence -> LC)
shorten_label <- function(s) {
  s <- as.character(s)
  s <- gsub("^(?i)NRPS[-_: ]?", "", s, perl = TRUE)
  s <- gsub("^(?i)PKS[-_: ]?",  "", s, perl = TRUE)
  s <- gsub("(?i)^low[ _-]?confidence$", "LC", s)
  s
}

# Nodes (weighted totals, initial)
nrps_nodes <- edges0 %>% group_by(nrps) %>% summarise(freq = sum(weight), .groups="drop") %>%
  transmute(id   = paste0("NRPS:", nrps),
            label_clean = shorten_label(nrps),
            kind = "NRPS", freq)
pks_nodes  <- edges0 %>% group_by(pks)  %>% summarise(freq = sum(weight), .groups="drop") %>%
  transmute(id   = paste0("PKS:",  pks),
            label_clean = shorten_label(pks),
            kind = "PKS",  freq)
nodes <- bind_rows(nrps_nodes, pks_nodes)

# Edges with prefixed ids
edges <- edges0 %>%
  transmute(from = paste0("NRPS:", nrps),
            to   = paste0("PKS:",  pks),
            weight)

# Keep only used nodes initially
used_ids <- unique(c(edges$from, edges$to))
nodes <- nodes %>% filter(id %in% used_ids)

# ------- Keep only one LC node: the one connected to 'b' -------
edges_labeled <- edges %>%
  left_join(nodes %>% select(id, label_clean, kind), by = c("from" = "id")) %>%
  rename(from_label = label_clean, from_kind = kind) %>%
  left_join(nodes %>% select(id, label_clean, kind), by = c("to" = "id")) %>%
  rename(to_label = label_clean, to_kind = kind) %>%
  mutate(fl = tolower(from_label), tl = tolower(to_label))

edges2 <- edges_labeled %>%
  filter(!(fl == "lc" | tl == "lc") | (fl == "lc" & tl == "b") | (tl == "lc" & fl == "b")) %>%
  select(from, to, weight)

# Recompute node frequencies from remaining edges
freq2 <- edges2 %>%
  pivot_longer(c(from, to), names_to = "end", values_to = "id") %>%
  group_by(id) %>% summarise(freq = sum(weight), .groups = "drop")

nodes2 <- nodes %>%
  semi_join(tibble(id = unique(c(edges2$from, edges2$to))), by = "id") %>%
  select(id, label_clean, kind) %>%
  left_join(freq2, by = "id") %>%
  mutate(freq = ifelse(is.na(freq), 0, freq),
         fill_group = factor(if_else(label_clean == "LC", "LC", kind),
                             levels = c("LC","NRPS","PKS")))  # legend order

# ---------- Fixed order around the circle ----------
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
         rank_in_group = ifelse(is.na(rank_in_group), 100 + rank(label_clean, ties.method="first"), rank_in_group))

# Build graph with filtered edges/nodes
g <- graph_from_data_frame(d = edges2, vertices = nodes2, directed = FALSE)

# Order: PKS(a,b,c,d) -> NRPS(1a,1b,2a,2b,2c) -> LC
ord <- V(g)$name[order(V(g)$group, V(g)$rank_in_group, decreasing = FALSE)]
g <- igraph::permute(g, match(ord, V(g)$name))

# Layout (circular) & draw arcs (NO edge labels)
layout_obj <- ggraph::create_layout(g, layout = "linear", circular = TRUE)
layout_obj$x <- layout_obj$x * 0.88
layout_obj$y <- layout_obj$y * 0.88

k_strength <- 0.55

set.seed(2024)
p_net <- ggraph(layout_obj) +
  ggraph::geom_edge_arc(aes(edge_width = weight, edge_alpha = weight),
                        strength = k_strength, lineend = "round", colour = "black") +
  scale_edge_width(range = c(0.6, 4.8), guide = "none") +
  scale_edge_alpha(range = c(0.18, 0.95), guide = "none") +

  # Nodes
  geom_node_point(aes(size = freq, fill = fill_group),
                  shape = 21, colour = "black", stroke = 0.6, alpha = 1) +
  scale_size(range = c(6, 22), guide = "none") +
  scale_fill_manual(
    values = c(LC = "#BDBDBD", NRPS = "#F8766D", PKS = "#00BFC4"),
    name   = "Type",
    breaks = c("LC","NRPS","PKS"),
    labels = c("Low-confidence","NRPS","PKS")
  ) +
  geom_node_text(aes(label = label_clean), size = 3.2, colour = "black") +

  coord_equal(clip = "off") +
  theme_void(base_size = 12) +
  theme(
    legend.position    = "bottom",
    legend.direction   = "horizontal",
    legend.box         = "horizontal",
    # 这里用 ggplot2::margin()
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

# Save
save_safe(p_net, paste0(out_base, "_network_circular_clean"), width = 12, height = 13)

message(">>> DONE. Output at: ", DIR_R_FIG())
