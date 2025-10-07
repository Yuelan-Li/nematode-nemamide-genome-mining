#!/usr/bin/env Rscript

suppressMessages({
  library(tidyverse)
  library(ggrepel)
  library(tibble)
  library(MASS)       # LDA / isoMDS
  library(tidyselect) # any_of 等
  library(grid)       # unit()
})
if (file.exists("src/R/fig_bootstrap.R")) source("src/R/fig_bootstrap.R")

message(">>> Script rev: r7g - in-panel labels (direction='y'), light nudge, white bg + panel border")

.require_pkg <- function(pkg, why = "") {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("需要 R 包 '%s'：install.packages('%s')%s",
                 pkg, pkg, if (nzchar(why)) paste0("  # ", why) else ""), call. = FALSE)
  }
}

# ---------- CLI ----------
parse_cli <- function(argv) {
  get_kv <- function(key) {
    hit <- grep(paste0("^--", key, "="), argv, value = TRUE)
    if (length(hit) > 0) return(sub(paste0("^--", key, "="), "", hit[1]))
    i <- which(argv == paste0("--", key)); if (length(i) > 0 && i < length(argv)) return(argv[i + 1])
    NULL
  }
  a_code  <- get_kv("code");  a_known <- get_kv("known"); a_base <- get_kv("base")
  a_size  <- get_kv("size");  a_debug <- get_kv("debug"); a_method <- get_kv("method")
  a_hwo   <- get_kv("hybrid_onehot"); a_hwp <- get_kv("hybrid_phys")
  a_sgen  <- get_kv("show_genus");    a_ldak  <- get_kv("lda_pca_k"); a_ldagr <- get_kv("lda_group")
  a_seed  <- get_kv("seed"); a_perp <- get_kv("perp"); a_tsit <- get_kv("tsne_iter")
  a_umapn <- get_kv("umap_n"); a_umapd <- get_kv("umap_md")

  if (is.null(a_code) || is.null(a_known)) {
    if (length(argv) < 3) stop(
"Usage:
  Rscript plot_A_substrate_pca.R --code <code.csv> --known <known.csv> --base <out_base>
    [--size <num>]
    [--method onehot|pcoa_blosum|physchem|hybrid|lda_onehot|lda_hybrid|
              mds_blosum|nmds_blosum|
              tsne_onehot|tsne_physchem|tsne_hybrid|
              umap_onehot|umap_physchem|umap_hybrid]
    [--hybrid_onehot <num>] [--hybrid_phys <num>]
    [--lda_pca_k <int>] [--lda_group a_type|pattern]
    [--seed <int>] [--perp <num>] [--tsne_iter <int>]
    [--umap_n <int>] [--umap_md <num>]
    [--show_genus 0|1] [--debug 1]",
      call. = FALSE)
  }

  list(
    code_file   = if (!is.null(a_code)) a_code else argv[1],
    known_file  = if (!is.null(a_known)) a_known else argv[2],
    out_base    = tools::file_path_sans_ext(basename(if (!is.null(a_base)) a_base else argv[3])),
    manual_size = suppressWarnings(if (!is.null(a_size) && grepl("^[0-9.]+$", a_size)) as.numeric(a_size) else NA_real_),
    debug_mode  = ifelse(is.null(a_debug), FALSE, a_debug %in% c("1","true","TRUE","yes","Y")),
    method      = ifelse(is.null(a_method) || a_method == "", "onehot", a_method),
    hybrid_onehot = suppressWarnings(if (!is.null(a_hwo) && grepl("^[0-9.]+$", a_hwo)) as.numeric(a_hwo) else 1.0),
    hybrid_phys   = suppressWarnings(if (!is.null(a_hwp) && grepl("^[0-9.]+$", a_hwp)) as.numeric(a_hwp) else 1.0),
    show_genus    = ifelse(is.null(a_sgen), TRUE, a_sgen %in% c("1","true","TRUE","yes","Y")),
    lda_pca_k     = suppressWarnings(if (!is.null(a_ldak) && grepl("^[0-9]+$", a_ldak)) as.integer(a_ldak) else 50L),
    lda_group     = ifelse(is.null(a_ldagr) || a_ldagr == "", "a_type", tolower(a_ldagr)),
    seed          = suppressWarnings(if (!is.null(a_seed) && grepl("^-?[0-9]+$", a_seed)) as.integer(a_seed) else 42L),
    perp          = suppressWarnings(if (!is.null(a_perp) && grepl("^[0-9.]+$", a_perp)) as.numeric(a_perp) else 30),
    tsne_iter     = suppressWarnings(if (!is.null(a_tsit) && grepl("^[0-9]+$", a_tsit)) as.integer(a_tsit) else 1000L),
    umap_n        = suppressWarnings(if (!is.null(a_umapn) && grepl("^[0-9]+$", a_umapn)) as.integer(a_umapn) else 15L),
    umap_md       = suppressWarnings(if (!is.null(a_umapd) && grepl("^[0-9.]+$", a_umapd)) as.numeric(a_umapd) else 0.1)
  )
}
cli <- parse_cli(commandArgs(trailingOnly = TRUE))
code_file     <- cli$code_file
known_file    <- cli$known_file
out_base      <- cli$out_base
manual_size   <- cli$manual_size
debug_mode    <- cli$debug_mode
method        <- cli$method
hyb_w_onehot  <- cli$hybrid_onehot
hyb_w_phys    <- cli$hybrid_phys
show_genus_lb <- cli$show_genus
lda_pca_k     <- cli$lda_pca_k
lda_group     <- cli$lda_group
seed          <- cli$seed
perp          <- cli$perp
tsne_iter     <- cli$tsne_iter
umap_n        <- cli$umap_n
umap_md       <- cli$umap_md
set.seed(seed)

# ---------- 数据 ----------
code_df  <- readr::read_csv(code_file, show_col_types = FALSE)
known_df <- readr::read_csv(known_file, show_col_types = FALSE)

if (!"A_type" %in% names(code_df)) {
  if ("Label" %in% names(code_df)) code_df <- code_df %>% mutate(A_type = as.character(Label))
  else code_df <- code_df %>% mutate(A_type = NA_character_)
}

norm_pattern <- function(x) {
  s <- trimws(as.character(x)); s[s == "" | is.na(s)] <- "A1"
  s1 <- tolower(gsub("[ _]", "-", s))
  dplyr::case_when(
    s1 %in% c("a1") ~ "A1",
    grepl("^nrps-?1a$", s1) | s1 == "1a" ~ "NRPS-1a",
    grepl("^nrps-?1b$", s1) | s1 == "1b" ~ "NRPS-1b",
    grepl("^nrps-?2a$", s1) | s1 == "2a" ~ "NRPS-2a",
    grepl("^nrps-?2b$", s1) | s1 == "2b" ~ "NRPS-2b",
    grepl("^nrps-?2c$", s1) | s1 == "2c" ~ "NRPS-2c",
    s1 %in% c("low-confidence","lowconfidence") ~ "Low-confidence",
    TRUE ~ "Low-confidence"
  )
}
if ("Pattern" %in% names(code_df)) code_df[["Pattern"]] <- gsub("，|；", ",", code_df[["Pattern"]])
code_df <- code_df %>%
  mutate(Pattern_cls = norm_pattern(dplyr::coalesce(.data$Pattern, NA_character_))) %>%
  mutate(Pattern_cls = factor(Pattern_cls,
    levels = c("NRPS-1a","NRPS-1b","NRPS-2a","NRPS-2b","NRPS-2c","Low-confidence","A1"),
    ordered = TRUE))

meta_cols   <- c("Full_ID","Species","Genus","Label","A_type","Pattern","Pattern_cls")
site_cols   <- setdiff(names(code_df), meta_cols)
nums_ok     <- suppressWarnings(!is.na(as.integer(site_cols)))
site_cols_n <- as.character(sort(as.integer(site_cols[nums_ok])))
select_cols <- intersect(site_cols_n, names(code_df))
if (length(select_cols) < 2) stop("未检测到足够的位点列；当前检测到: ", paste(select_cols, collapse=","), call.=FALSE)
message(">>> detected site columns: ", length(select_cols), " -> ",
        paste(head(select_cols, 8), collapse=","), if (length(select_cols)>8) ", ...")

code_df <- code_df %>%
  mutate(across(all_of(select_cols), ~ { x <- toupper(as.character(.)); x[is.na(x)|x==""] <- "-"; x })) %>%
  rowwise() %>%
  { max_gaps <- max(3, ceiling(length(select_cols) * 0.20)); filter(., sum(c_across(all_of(select_cols)) == "-") < max_gaps) } %>%
  ungroup()
cat("✅ 剩余 A domain 数量:", nrow(code_df), "\n")

# ---------- 特征 ----------
default_w <- 1
weights <- setNames(rep(default_w, length(select_cols)), select_cols)
w_master <- c("229"=3,"230"=3,"235"=0,"236"=5,"239"=5,"240"=5,"241"=3,"243"=3,"244"=5,
              "268"=5,"269"=5,"270"=5,"271"=5,"278"=3,"279"=3,"282"=3,"285"=5,
              "299"=5,"301"=0,"304"=3,"322"=5,"323"=3,"324"=0,"326"=0,"330"=3,"331"=2.5,
              "517"=0,"518"=1,"519"=0,"521"=1)
hit <- intersect(names(w_master), names(weights)); if (length(hit)>0) weights[hit] <- w_master[hit]

aa_list <- c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y","-")
encode_aa <- function(aa) as.numeric(aa_list == aa)
encode_row_onehot <- function(row) {
  vec <- c()
  for (col in select_cols) {
    aa <- row[[col]]; w <- as.numeric(weights[[col]])
    vec <- c(vec, encode_aa(aa) * w)
  }
  vec
}
encoded_matrix_onehot <- t(apply(code_df, 1, encode_row_onehot))
rownames(encoded_matrix_onehot) <- code_df$Full_ID
var_cols_oh <- apply(encoded_matrix_onehot, 2, var)
encoded_matrix_onehot <- encoded_matrix_onehot[, var_cols_oh > 0, drop = FALSE]

AA <- c("A","R","N","D","C","Q","E","G","H","I","L","K","M","F","P","S","T","W","Y","V")
B62 <- matrix(
  c(
    4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0,
    -1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3,
    -2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3,
    -2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3,
    0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,
    -1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2,
    -1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2,
    0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3,
    -2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3,
    -1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3,
    -1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1,
    -1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2,
    -1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1,
    -2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1,
    -1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2,
    1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2,
    0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0,
    -3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3,
    -2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1,
    0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4
  ), nrow = 20, byrow = TRUE, dimnames = list(AA, AA)
)
s_max <- 11; gap_penalty <- 8
aa_cost <- function(a, b) {
  a <- toupper(as.character(a)); b <- toupper(as.character(b))
  if (is.na(a) || a == "" || a == "-") a <- "_GAP_"
  if (is.na(b) || b == "" || b == "-") b <- "_GAP_"
  if (a %in% AA && b %in% AA) { s <- B62[a,b,drop=TRUE]; return(s_max - s) }
  s_max + gap_penalty
}
.build_blosum_dist <- function(df) {
  n <- nrow(df)
  D <- matrix(0, n, n); rownames(D) <- colnames(D) <- df$Full_ID
  pairs <- which(upper.tri(D), arr.ind = TRUE)
  np <- nrow(pairs); report_every <- max(1000L, floor(np/8))
  for (r in seq_len(np)) {
    i <- pairs[r,1]; j <- pairs[r,2]; csum <- 0
    for (col in select_cols) csum <- csum + as.numeric(weights[[col]]) * aa_cost(df[[col]][i], df[[col]][j])
    if (!is.finite(csum)) csum <- s_max + gap_penalty
    D[i,j] <- csum; D[j,i] <- csum
    if (r %% report_every == 0) message(">>> BLOSUM distance: ", r, "/", np, " pairs")
  }
  diag(D) <- 0
  as.dist(D)
}
build_pcoa_coords <- function(df) {
  D <- .build_blosum_dist(df)
  cmd <- cmdscale(D, k = 2, eig = TRUE)
  as.data.frame(cmd$points)[,1:2,drop=FALSE] %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID")
}

# 理化性质矩阵
aa_prop <- tribble(
  ~AA, ~H, ~V, ~P,
  "A", 1.8, 88.6, 8.1, "R",-4.5,173.4,10.5, "N",-3.5,114.1,11.6,
  "D",-3.5,111.1,13.0, "C", 2.5,108.5, 5.5, "Q",-3.5,143.8,10.5,
  "E",-3.5,138.4,12.3, "G",-0.4, 60.1, 9.0, "H",-3.2,153.2,10.4,
  "I", 4.5,166.7, 5.2, "L", 3.8,166.7, 4.9, "K",-3.9,168.6,11.3,
  "M", 1.9,162.9, 5.7, "F", 2.8,189.9, 5.2, "P",-1.6,112.7, 8.0,
  "S",-0.8, 89.0, 9.2, "T",-0.7,116.1, 8.6, "W",-0.9,227.8, 5.4,
  "Y",-1.3,193.6, 6.2, "V", 4.2,140.0, 5.9
)
aa2prop <- function(aa_char) {
  m <- match(aa_char, aa_prop$AA)
  tibble(H = ifelse(is.na(m), NA_real_, aa_prop$H[m]),
         V = ifelse(is.na(m), NA_real_, aa_prop$V[m]),
         P = ifelse(is.na(m), NA_real_, aa_prop$P[m]))
}
build_physchem_matrix <- function(df, weights, debug_mode = FALSE, out_base = "out") {
  blocks <- vector("list", length(select_cols))
  for (k in seq_along(select_cols)) {
    col <- select_cols[k]
    props <- purrr::map_dfr(df[[col]], aa2prop)
    w <- as.numeric(weights[[col]])
    props <- mutate(props, H = H * w, V = V * w, P = P * w)
    names(props) <- paste0(col, "_", names(props))
    blocks[[k]] <- props
  }
  mat <- bind_cols(blocks) %>% as.matrix()
  storage.mode(mat) <- "double"; rownames(mat) <- df$Full_ID
  for (j in seq_len(ncol(mat))) {
    v <- mat[, j]; if (anyNA(v)) { v[is.na(v)] <- mean(v, na.rm = TRUE); mat[, j] <- v }
  }
  vvar <- apply(mat, 2, var); keep <- vvar > 0 & is.finite(vvar)
  mat <- mat[, keep, drop = FALSE]
  if (debug_mode) {
    dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
    writeLines(c(paste0("kept_cols=", ncol(mat))), file.path(DIR_R_FIG(), paste0(out_base, "_debug_physchem_dropped_cols.txt")))
  }
  mat
}

build_hybrid_matrix <- function() {
  phys_mat <- build_physchem_matrix(code_df, weights, debug_mode, out_base)
  z_onehot <- scale(encoded_matrix_onehot, center = TRUE, scale = TRUE)
  z_phys   <- scale(phys_mat,              center = TRUE, scale = TRUE)
  z_onehot <- (z_onehot / sqrt(ncol(z_onehot))) * hyb_w_onehot
  z_phys   <- (z_phys   / sqrt(ncol(z_phys)))   * hyb_w_phys
  cbind(z_onehot, z_phys)
}

lda_coords_from_matrix <- function(X, groups, npc = 50, sd_tol = 1e-8) {
  Xz <- scale(X, center = TRUE, scale = TRUE)
  pc <- prcomp(Xz, scale. = FALSE)
  groups <- factor(groups)
  Kmax <- min(npc, ncol(pc$x), nrow(pc$x) - length(unique(groups)))
  if (!is.finite(Kmax) || Kmax < 2) {
    warning("LDA: effective PCA dims < 2, fallback to PCA")
    return(as.data.frame(pc$x[, 1:2]) %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID"))
  }
  try_k <- unique(pmax(2, c(Kmax, 30, 15)))
  for (K in try_k) {
    Z <- pc$x[, 1:K, drop = FALSE]
    gsplit <- split(as.data.frame(Z), groups)
    min_sd <- sapply(seq_len(ncol(Z)), function(j) min(sapply(gsplit, function(df) sd(df[[j]], na.rm = TRUE))))
    keep <- which(is.finite(min_sd) & (min_sd > sd_tol))
    if (length(keep) < 2) next
    Z2 <- Z[, keep, drop = FALSE]
    fit <- try(MASS::lda(x = Z2, grouping = groups, tol = 1e-6), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      LD  <- as.matrix(Z2) %*% fit$scaling
      colnames(LD) <- paste0("LD", seq_len(ncol(LD)))
      df <- as.data.frame(LD)
      if (ncol(df) >= 2) return(df[, 1:2, drop = FALSE] %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID"))
    }
  }
  as.data.frame(pc$x[, 1:2]) %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID")
}

.coords_from_tsne <- function(X, perp = 30, max_iter = 1000, seed = 42) {
  .require_pkg("Rtsne", "t-SNE")
  set.seed(seed)
  Xz <- scale(X, center = TRUE, scale = TRUE)
  fit <- Rtsne::Rtsne(Xz, dims = 2, perplexity = perp, max_iter = max_iter,
                      verbose = FALSE, check_duplicates = FALSE)
  emb <- as.data.frame(fit$Y); names(emb) <- c("PC1","PC2"); rownames(emb) <- rownames(Xz)
  emb %>% tibble::rownames_to_column("Full_ID")
}
.coords_from_umap <- function(X, n_neighbors = 15, min_dist = 0.1, seed = 42) {
  .require_pkg("uwot", "UMAP")
  set.seed(seed)
  Xz <- scale(X, center = TRUE, scale = TRUE)
  Y <- uwot::umap(Xz, n_neighbors = n_neighbors, min_dist = min_dist, n_components = 2,
                  metric = "euclidean", verbose = FALSE, ret_model = FALSE)
  emb <- as.data.frame(Y); names(emb) <- c("PC1","PC2"); rownames(emb) <- rownames(Xz)
  emb %>% rownames_to_column("Full_ID")
}
.coords_from_mds <- function(D) {
  md <- cmdscale(D, k = 2)
  as.data.frame(md) %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID")
}
.coords_from_nmds <- function(D) {
  init <- cmdscale(D, k = 2)
  fit <- MASS::isoMDS(D, y = init, k = 2, maxit = 200, trace = FALSE)
  as.data.frame(fit$points) %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID")
}

build_hybrid_coords <- function() {
  X <- build_hybrid_matrix()
  pc <- prcomp(X, scale. = FALSE)
  as.data.frame(pc$x[, 1:2]) %>% setNames(c("PC1","PC2")) %>% rownames_to_column("Full_ID")
}
safe_prcomp_df <- function(M, label) {
  pc <- prcomp(M, scale. = TRUE)
  out <- as.data.frame(pc$x)
  setNames(out[,1:2,drop=FALSE], c("PC1","PC2")) %>% rownames_to_column("Full_ID")
}

get_groups <- function(kind = "a_type") {
  kind <- tolower(kind)
  if (kind == "pattern") factor(code_df$Pattern_cls) else factor(sub("-.*$", "", as.character(code_df$A_type)))
}

get_coords <- function(method) {
  tryCatch({
    if (method == "onehot")              safe_prcomp_df(encoded_matrix_onehot, "onehot")
    else if (method == "pcoa_blosum")    build_pcoa_coords(code_df)
    else if (method == "physchem")       safe_prcomp_df(build_physchem_matrix(code_df, weights, debug_mode, out_base), "physchem")
    else if (method == "hybrid")         build_hybrid_coords()
    else if (method == "lda_onehot")     lda_coords_from_matrix(encoded_matrix_onehot, get_groups(lda_group), npc = lda_pca_k)
    else if (method == "lda_hybrid")     lda_coords_from_matrix(build_hybrid_matrix(), get_groups(lda_group), npc = lda_pca_k)
    else if (method == "mds_blosum")     .coords_from_mds(.build_blosum_dist(code_df))
    else if (method == "nmds_blosum")    .coords_from_nmds(.build_blosum_dist(code_df))
    else if (method == "tsne_onehot")    .coords_from_tsne(encoded_matrix_onehot, perp = perp, max_iter = tsne_iter, seed = seed)
    else if (method == "tsne_physchem")  .coords_from_tsne(build_physchem_matrix(code_df, weights, debug_mode, out_base), perp, tsne_iter, seed)
    else if (method == "tsne_hybrid")    .coords_from_tsne(build_hybrid_matrix(), perp, tsne_iter, seed)
    else if (method == "umap_onehot")    .coords_from_umap(encoded_matrix_onehot, n_neighbors = umap_n, min_dist = umap_md, seed = seed)
    else if (method == "umap_physchem")  .coords_from_umap(build_physchem_matrix(code_df, weights, debug_mode, out_base), umap_n, umap_md, seed)
    else if (method == "umap_hybrid")    .coords_from_umap(build_hybrid_matrix(), n_neighbors = umap_n, min_dist = umap_md, seed = seed)
    else stop("Unknown --method: ", method)
  }, error = function(e) {
    message(">>> [WARN] method '", method, "' failed: ", conditionMessage(e))
    safe_prcomp_df(encoded_matrix_onehot, "onehot")
  })
}
coords <- get_coords(method)

# ---------- 映射 & 绘图数据 ----------
pca_df <- as_tibble(coords) %>%
  left_join(
    dplyr::select(code_df, dplyr::any_of(c("Full_ID","Species","Genus","A_type","Pattern_cls"))),
    by = "Full_ID"
  ) %>%
  left_join(
    dplyr::select(known_df, dplyr::any_of(c("Full_ID","Label"))),
    by = "Full_ID"
  ) %>%
  mutate(
    Substrate = ifelse(is.na(Label),"Unknown",Label),
    Type      = ifelse(Substrate == "Unknown", "Unknown", "Validated"),
    LabelTag  = ifelse(Type=="Unknown", Genus, NA_character_)
  )

set.seed(seed)
pca_df <- pca_df %>% mutate(PC1_jitter = PC1 + rnorm(n(), sd = 0.3),
                            PC2_jitter = PC2 + rnorm(n(), sd = 0.3))

unknown_colors <- c("A1"="#1f78b4","A2"="#33a02c","A4"="#e31a1c","A3"="#ff7f00","Other"="grey60")
shape_values   <- c("NRPS-1a"=16,"NRPS-1b"=17,"NRPS-2a"=15,"NRPS-2b"=18,"NRPS-2c"=10,"Low-confidence"=3,"A1"=8)

size_unknown_pt  <- ifelse(is.na(manual_size), 2.4, manual_size)
size_valid_pt    <- ifelse(is.na(manual_size), 5.2, max(3.0, manual_size*2.2))
size_unknown_lab <- ifelse(is.na(manual_size), 2.4, max(1.2, manual_size*1.2))
label_size_val   <- ifelse(is.na(manual_size), 4.0, max(1.8, manual_size*2.0))

title_txt <- switch(method,
  onehot="PCA (one-hot) of A domain selectivity code",
  pcoa_blosum="PCoA (BLOSUM62) of A domain selectivity code",
  physchem="PCA (AA properties) of A domain selectivity code",
  hybrid="PCA (hybrid: one-hot + AA properties)",
  lda_onehot="LDA (one-hot) projection",
  lda_hybrid="LDA (hybrid) projection",
  mds_blosum="MDS (BLOSUM distance) of A domain selectivity code",
  nmds_blosum="non-metric MDS (BLOSUM distance) of A domain selectivity code",
  tsne_onehot=sprintf("t-SNE (one-hot), perp=%.1f", perp),
  tsne_physchem=sprintf("t-SNE (AA properties), perp=%.1f", perp),
  tsne_hybrid=sprintf("t-SNE (hybrid), perp=%.1f", perp),
  umap_onehot=sprintf("UMAP (one-hot), n=%d, min_dist=%.2f", umap_n, umap_md),
  umap_physchem=sprintf("UMAP (AA properties), n=%d, min_dist=%.2f", umap_n, umap_md),
  umap_hybrid=sprintf("UMAP (hybrid), n=%d, min_dist=%.2f", umap_n, umap_md),
  "A domain selectivity code"
)

# ---- 让标签靠近点、但不遮挡（在面板内部排布）----
xr <- range(pca_df$PC1_jitter, na.rm = TRUE); xspan <- diff(xr)

p <- ggplot(pca_df, aes(x = PC1_jitter, y = PC2_jitter)) +
  geom_point(
    data = subset(pca_df, Type=="Unknown"),
    aes(color = A_type, shape = Pattern_cls),
    size = size_unknown_pt, alpha = 0.6
  )

if (isTRUE(show_genus_lb)) {
  p <- p + ggrepel::geom_text_repel(
    data = subset(pca_df, Type=="Unknown" & !is.na(LabelTag) & LabelTag != "" ),
    aes(label = LabelTag, color = A_type),
    size = size_unknown_lab, alpha = 0.85,
    box.padding   = unit(1.8, "mm"),
    point.padding = unit(1.2, "mm"),
    max.overlaps = Inf, min.segment.length = 0,
    segment.size = 0.16, segment.alpha = 0.55, segment.linetype = "dashed",
    force = 0.8, force_pull = 0.03, seed = seed + 1
  )
}

# 先画验证点
p <- p + geom_point(
  data = subset(pca_df, Type=="Validated"),
  aes(color = A_type, shape = Pattern_cls),
  size = size_valid_pt, stroke = 0.8, alpha = 1
)

# ——Validated 标签：仅纵向避让，小幅右移；面板内部——
label_nudge <- xspan * 0
p <- p +
  ggrepel::geom_text_repel(
    data = subset(pca_df, Type=="Validated"),
    aes(label = Substrate, color = A_type),
    size = label_size_val,
    direction = "y",                 # 只沿Y方向排布
    nudge_x = label_nudge,           # 轻微右移
    box.padding   = unit(2.6, "mm"),
    point.padding = unit(2.0, "mm"),
    max.overlaps = Inf, min.segment.length = 0,
    segment.size = 0.22, segment.alpha = 0.65, segment.linetype = "dashed",
    seed = seed + 2
  ) +
  # 给右侧留白（但仍在面板内）
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.18)))

# 叠加一次点，保证点在最上层
p <- p +
  geom_point(
    data = subset(pca_df, Type=="Unknown"),
    aes(color = A_type, shape = Pattern_cls),
    size = size_unknown_pt, alpha = 0.8
  ) +
  geom_point(
    data = subset(pca_df, Type=="Validated"),
    aes(color = A_type, shape = Pattern_cls),
    size = size_valid_pt, stroke = 0.8, alpha = 1
  ) +
  scale_shape_manual(values = shape_values, drop = FALSE) +
  scale_color_manual(values = unknown_colors)

# 主题
base_font <- 16
legend_pt <- max(3.6, size_unknown_pt*0.9)
p <- p +
  theme_classic(base_size = base_font) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    axis.line        = element_blank(),
    panel.grid       = element_blank(),
    axis.text        = element_text(size = base_font),
    axis.title       = element_blank(),
    plot.title       = element_text(size = 1.4 * base_font, face = "bold"),
    legend.title     = element_text(size = 1.25 * base_font, face = "bold"),
    legend.text      = element_text(size = 1.10 * base_font),
    legend.key       = element_rect(fill = "white", colour = NA),
    legend.background= element_rect(fill = "white", colour = NA),
    legend.key.size  = unit(14, "pt"),
    legend.key.width = unit(22, "pt"),
    legend.spacing.y = unit(6, "pt"),
    plot.margin      = unit(c(8, 60, 8, 8), "pt")
  ) +
  coord_cartesian(clip = "off") +
  labs(title = title_txt, x = NULL, y = NULL) +
  guides(
    color = guide_legend(title = "A_type", override.aes = list(size = legend_pt)),
    shape = guide_legend(title = "Pattern", override.aes = list(size = legend_pt))
  )

# ================== Debug（仅 --debug 1） ==================
if (isTRUE(debug_mode)) {
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(
    dplyr::select(pca_df, dplyr::any_of(
      c("Full_ID","Species","Genus","A_type","Pattern_cls","Label","Substrate","Type",
        "PC1","PC2","PC1_jitter","PC2_jitter")
    )),
    file.path(DIR_R_FIG(), paste0(out_base, "_debug_pca_points.csv"))
  )
  filtered_cols <- c("Full_ID","Species","Genus","A_type","Pattern_cls", select_cols)
  readr::write_csv(
    dplyr::select(code_df, dplyr::any_of(filtered_cols)),
    file.path(DIR_R_FIG(), paste0(out_base, "_debug_filtered_code.csv"))
  )
}

# ---------- 保存 ----------
save_safe <- function(p, out_base, width_in = 32, height_in = 24, units_in = "cm") {
  dir.create(DIR_R_FIG(), showWarnings = FALSE, recursive = TRUE)
  fig_id   <- .build_name(out_base)
  svg_path <- fig_path(paste0(fig_id, ".svg"))
  pdf_path <- fig_path(paste0(fig_id, ".pdf"))
  used <- FALSE
  if (exists("save_fig", mode = "function")) {
    try({ save_fig(p, fig_id, width = width_in, height = height_in); used <- TRUE; message(">>> Saved via save_fig()") }, silent = TRUE)
  }
  if (!used) {
    ggsave(filename = svg_path, plot = p, width = width_in, height = height_in, units = units_in, dpi = 300)
    ggsave(filename = pdf_path, plot = p, width = width_in, height = height_in, units = units_in, device = "pdf")
    message("Saved: ", svg_path); message("Saved: ", pdf_path)
  }
}
save_safe(p, out_base)
message("✅ 图已保存（R_fig/，基名：", out_base, "）")
